# SAD ↔ Bmad 格子比較ツール

SAD の格子を `util_programs/sad_to_bmad/sad_to_bmad.py` で Bmad に変換し、SAD と Bmad (Tao) の
周期解の Twiss・閉軌道と、要素ごとの転送行列を比べるための道具。

このリポジトリは公開の fork。SuperKEKB の非公開の格子やチェンバー形状をここに置かない。
`run_compare.sh` の作業フォルダ (`compare_*/`) は `.gitignore` で除いてある。

## 前提

- SAD をビルド済み (`bin/gs`)。Bmad をビルド済み (`production/bin/tao`、`sad_to_bmad_postprocess`)
- SAD の場所は環境変数 `SAD_GS`、Bmad の場所は `ACC_ROOT_DIR`
  (未設定なら、このフォルダの1つ上を bmad-ecosystem の根とみなす)

## 使い方

```bash
SAD_GS=/path/to/SAD/bin/gs sad_bmad_compare/run_compare.sh bmad-doc/lattices/sad_lattices/sler_1689.sad ASC
```

引数は SAD の格子ファイルと、使うビームラインの名前 (`FFS USE=` に渡す名前。`sler_1689` は `ASC`、`sher_5768` は `ASCE`)。3つめの引数で作業フォルダを指定できる。

やること:

1. 格子ファイルの最初の `FFS` 行より前 (格子の定義) だけを取り出す。最適化などの命令は使わない
2. SAD で周期解 (`CELL; CALC;`、RFSW オフの4次元、δ=0) を解き、各要素の入口での Twiss と閉軌道を
   `sad_twiss.dat` に、各要素の4×4の転送行列 (`TransferMatrix[i,i+1]`) を `sad_mat.dat` に書く
3. `sad_to_bmad.py` で変換する (FSHIFT があれば `sad_to_bmad_postprocess` も走る)
4. Tao で各要素の出口の Twiss・閉軌道 (`bmad_twiss.txt`) と `mat6` (`bmad_mat.txt`) を全桁で書く
5. 比べる
   - `compare_twiss.py`:要素名と s (1 mm 以内) で照合し、チューン・周長と、各量の最大差 (β は比、ほかは差) を出す
   - `compare_mat.py`:SAD と Bmad の共通の区切り (同じ名前・同じ s) のあいだの区間ごとに転送行列の積を比べる。
     さらに、SAD の一周の行列で区間を1つずつ Bmad の行列に入れ替え、チューンがどれだけ動くかで順位を付ける

## ファイル

| ファイル | 中身 |
|---|---|
| `run_compare.sh` | 上の1〜5をまとめて流す |
| `sad/twiss_dump.sad`, `sad/mat_dump.sad` | SAD に流す命令 (格子のあとにつなげる) |
| `tao_dump.sh`, `tao_mat_dump.sh` | Tao から全桁で書き出す |
| `compare_twiss.py`, `compare_mat.py` | 比較 |
| `fodo/fodo.sad`, `fodo/fodo.bmad` | どちらかを作り直したあとの確認用の FODO |

## 確認用の FODO

1 GeV 電子、周期解。両方で β_x = 8.2298 m、β_y = 6.0774 m、チューン 0.054281 (両面) になること。

```bash
$SAD_GS sad_bmad_compare/fodo/fodo.sad < /dev/null
echo -e 'show universe\nexit' | production/bin/tao -lat sad_bmad_compare/fodo/fodo.bmad -noplot
```

SAD の `K1` は長さで積分した値 (1/m)、Bmad の `k1` は単位長さあたり (1/m²)。L = 0.2 m で SAD K1 = 0.3 ↔ Bmad k1 = 1.5。

## 落とし穴

- SAD のトップレベルは MAIN の文法なので `Get["..."]` が使えない。格子と命令を1つのファイルにつなげて流す
- ビームラインの最初の要素は MARK にする。FFS の `end;` のあとに `STOP;` を置かないと入力待ちになる
- SAD の `Write` は長い行を折り返すので、書き出しには `WriteString` を使う
- SAD の `EX`, `EPX` は正規モード座標の分散。Bmad の `eta_x` と比べるのは物理分散の `PEX`, `PEPX`
- SAD の Twiss は要素の入口、Tao の `lat_list` は出口の値
- Tao の `pipe lat_list` は、欄の指定が 200 文字を超えると、出力が多すぎると、`call` で読ませると、何も出さない。
  欄を2回に分け、要素を 1000 個 (行列は 200 個) ずつ区切って、標準入力から直接流している

## sler_1689 (LER) の比較結果と、Bmad 側の修正

`bmad-doc/lattices/sad_lattices/sler_1689.sad`、周期解、RF オフ、δ=0。

| 項目 | SAD | Bmad 修正前 | Bmad 修正後 |
|---|---|---|---|
| ν_x | 44.530000 | 44.529947 | 44.529978 |
| ν_y | 46.570000 | 46.568125 | 46.569900 |
| β_x* (m) | 0.032000 | 0.031945 | 0.031977 |
| β_y* (mm) | 0.27000 | 0.26335 | 0.26977 |
| β_x ビートの最大 | — | 0.23% | 0.10% |
| β_y ビートの最大 | — | 2.8% | 0.12% |

修正前の差は、ほぼすべて IR ソレノイド内の最終収束四極 QC1 のスライス (`sad_mult`、k1≠0) から来ていた。
ビームはソレノイド内で約 2 mrad の角度で QC1 を通り、SAD (`tsolqu`) は厳密な運動学で解くが、
Bmad の `sol_quad_mat6_calc` は近軸の線形行列なので、p⊥² の項 (例:M34 の相対差 1.5·py² ≈ 6.6e-6) が落ちていた。

修正 (`bmad/low_level/track_a_sad_mult.f90`):`sol_quad_mat6_calc` の前後に、補正のハミルトニアン
H_c = −√(P²−π²) + P − π²/(2P) (厳密と近軸の運動項の差、π はソレノイド中の運動量) の流れを長さ ll/2 ずつ挟む
(SAD の `tsolqu` と同じ2次の対称分割)。|π| が保存されるので H_c の流れは π の回転として厳密に解け、転送行列は解析的に出す。
確認したこと:

- QC1 のスライスで、解析行列と差分の行列 (`mat6_calc_method = tracking`) の差は 5e-13、シンプレクティック誤差は 6e-15
- 逆向き追跡で元に戻る (`backwards_time_track_test` の dOrb ~ 1e-14)
- 回帰テストの `SAD_MULT1` の Bmad_Standard の値は PTC の値に近づいた (x の差 2.1e-8 → 1.3e-8 など)
- 回帰テストで値が変わったのは `SAD_MULT1` を使う個所と `sad_test` だけで、その期待値 (`output.correct`) を更新した。
  `fixer_test` の 12 件は修正前の上流のコードでも落ちる

残りの差 (ν_y で 1e-4) は IR とアークに半々で、QC1 の問題ではない。

## sher_5768 (HER) の比較結果

`bmad-doc/lattices/sad_lattices/sher_5768.sad` (ビームライン `ASCE`)、周期解、RF オフ、δ=0。同じ修正で HER も合う。

| 項目 | SAD | Bmad 修正前 | Bmad 修正後 |
|---|---|---|---|
| ν_x | 45.530000 | 45.529986 | 45.530000 |
| ν_y | 43.570000 | 43.569041 | 43.570009 |
| β_x* (m) | 0.025000 | — | 0.0249996 |
| β_y* (mm) | 0.30000 | — | 0.30004 |
| β_x ビートの最大 | — | 0.047% | 0.0036% |
| β_y ビートの最大 | — | 1.4% | 0.023% |

修正後の要素ごとの行列の差は最大 3e-7 (アークの六極) で、チューンへの寄与は 4e-7。
