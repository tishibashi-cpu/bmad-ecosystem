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
| `fortran/rad_int_dump.f90` | Bmad の要素ごとの放射積分 i0, i2 を書き出す |
| `photons/photon_dump.sad` | SAD の `PhotonList` を書き出す |
| `photons/compare_photons.py` | synrad3d の光子と SAD の `PhotonList` を要素のまとまりごとに比べる |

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

## 放射光の比較 (synrad3d と SAD の PhotonList)

変換した格子で synrad3d が出す光子 (数、エネルギー、鉛直の角度) を、SAD が同じ格子で出す光子と比べる。
synrad3d の壁は試験用の大きな箱を使う (実際のチェンバー形状はこの fork に置かない)。

1. Bmad の要素ごとの放射積分

   ```bash
   R=$ACC_ROOT_DIR/production
   gfortran -O2 -cpp -fdollar-ok -ffree-line-length-none -I$R/modules sad_bmad_compare/fortran/rad_int_dump.f90 \
     -o rad_int_dump -L$R/lib -Wl,-rpath,$R/lib -lbmad -lsim_utils -lforest
   ./rad_int_dump sler_1689.bmad rad_int.txt          # 硬い端
   ./rad_int_dump sler_1689.bmad rad_int.txt fringe   # 偏向磁石の端を F1 の直線の立ち上がりにする
   ```

   U0、減衰分配数、エネルギーの広がり、エミッタンスも画面に出す。

   i0 の和に 5α/(2√3) を掛けると1粒子1周あたりの光子数、i2 から U0 = Cγ E⁴ I2 / (2π) が出る。

2. SAD の光子。格子、`FFS USE=...;`、粒子数と区間、`photons/photon_dump.sad` をつなげて流す。
   `sFrom > sTo` なら周の始まりをまたぐ。SADScript では `_` が型の記号なので、変数名に `_` を使わない

   ```bash
   { cat lat.sad; echo "FFS USE=ASC;"; echo "np0=20000; sFrom=3016.3055768437-20; sTo=20;"; \
     cat sad_bmad_compare/photons/photon_dump.sad; } > photons.sad
   $SAD_GS photons.sad < /dev/null
   ```

3. synrad3d。`ix_ele_track_start`, `ix_ele_track_end` で同じ区間を選び、`emit_a = emit_b = sig_pz = 0`、
   `allow_reflections = F` にする。壁は断面を細かく (0.5 m ごとなど) 置く。断面が粗いと、patch のある区間に
   偏向磁石が入り、`INITIALIZED PHOTON IS OUTSIDE THE WALL` になる

4. 比べる

   ```bash
   sad_bmad_compare/photons/compare_photons.py synrad3d.dat rad_int.txt sad_photons_by_ele.dat sad_photons.dat \
     QC1LP,QC1RP,QC2LP,QC2RP,BLC1LP1,BLC1LP2,BLC1RP,BLCWRP 0.125:BLC1LP1,BLC1LP2,BLC1RP,BLCWRP
   ```

   最後の引数は、端の場の放射 (下の「偏向磁石の端の場の放射」) を入れたときに使う。偏向磁石の外 0.125 m (F1/2) 以内の
   光子をその磁石のまとまりに入れる。SAD は端の場の放射をすべて磁石の中に置くので、こうしないと光子が数 % ずれて見える

### 直したところ

比較の途中で、3つの不具合を直した (この作業ブランチ)。

| どこ | 症状 | 原因と修正 |
|---|---|---|
| Bmad `wall3d_mod.f90` `mark_patch_regions` | 最後の patch しか印が付かない | patch を探すループに `exit` が無く、いつも最後の patch を拾っていた |
| Bmad `wall3d_mod.f90` `wall3d_d_radius` | `WALL3D RADIUS CALCULATION FAILURE IN PATCH ELEMENT: ESLP4000` で止まる | pitch のある patch の中では、光子の s が patch の [s_start, s] の外に出ることがある。そのときは patch の中央の s で壁の区間を選ぶ |
| Bmad `photon_init_mod.f90` `bend_photon_vert_angle_init` | 偏向磁石の光子の鉛直角が、理論より 10〜25% 広く、中央値が 0 からずれる | `inv_prob_pt(0)` が初期化されておらず、積分確率が 0.45〜0.55 の光子 (全体の 10%) で、補間が区間の外を評価していた。1 を入れた |
| SAD `src/photons.f` `tphrec` (SAD の fork) | `PhotonList` の向きが、ビームの角度と放射の開き角の両方で2倍になる | `tforbitgeo` で回した座標系 `gv1` に、角度をもう一度かけていた。回す前の `gv` を使う |

最後の2つは、ρ = 80.5 m の偏向磁石で、光子のエネルギーごとの鉛直角 (|γψ| の中央値) を K 関数から出した理論値と比べて確かめた
(直したあと、Bmad は理論の ±1%、SAD はガウス分布の近似のため理論の −1〜−9%)。
Bmad の2つの修正のあとも、回帰試験はもとから落ちる `fixer_test` の 12 件だけが落ちる。

### sler_1689 の衝突点のまわり (|s| < 20 m) の結果

SAD 20000 粒子、synrad3d 48 万光子。1粒子1周あたり。角度は µrad で、1 keV 以上の光子の |y' − 中央値| の中央値。

| まとまり | 光子数 Bmad/SAD | エネルギー Bmad/SAD | 鉛直角の広がり Bmad | SAD |
|---|---|---|---|---|
| BLC1RP | 0.996 | 1.043 | 50.0 | 50.2 |
| BLC1LP1 | 1.000 | 1.052 | 53.0 | 54.4 |
| BLCWRP | 0.998 | 1.032 | 41.0 | 38.7 |
| BLC1LP2 | 0.989 | 1.033 | 32.0 | 38.4 |
| QC1LP | 0.985 | 1.028 | 715 | 713 |
| QC1RP | 0.996 | 1.029 | 722 | 751 |
| QC2RP | 0.994 | 0.965 | 344 | 356 |
| QC2LP | 0.983 | 1.006 | 433 | 433 |
| 計 | 0.994 (8.586 / 8.639) | 1.039 (4352 / 4190 eV) | | |

上の表は端の場の放射を入れない (硬い端の) 結果。入れた結果は次の節。

- 光子数は 1% ほどで合う。synrad3d のエネルギーの和は Bmad の放射積分 (4339 eV) と統計の範囲で合う
- 偏向磁石のエネルギーが 3〜5% 多いのは、端の場 (F1) の扱いの違い。SAD は F1 の長さにわたって磁場を直線的に立ち上げて
  その中でも放射させる。Bmad の放射積分と synrad3d は硬い端として扱うので、∫g² ds を磁石1台あたり g²F1/3 だけ多く数える
  (BLC1 で F1/(3L) ≈ 5%)。リング全体の U0 では、LER で Bmad 2.080 MeV、SAD 1.855 MeV (+12%。おもに F1 が 0.11 m あるウィグラーの
  短い偏向磁石)。この差を補正すると Bmad 1.864 MeV で 0.5% の差になる。HER は Bmad 2.501、補正後 2.435、SAD 2.415 MeV
- QC1 のエネルギーの 3% の差は、放射積分の段階でも見えている (+2〜4%)。原因はまだ調べていない
- 四極の鉛直角の中央値は、Bmad (局所の座標) と SAD (全体の座標) で 10〜30 µrad 違う。IR の座標系の傾き (patch の pitch) の分と思われる

### 偏向磁石の端の場の放射

synrad3d に `sr3d_params%bend_fringe_radiation` (論理値、既定は F) を足した。T にすると、偏向磁石の両端で、
長さ F1 = 12·fint·hgap の直線的な立ち上がりを端を中心に置き (端の外 F1/2 で 0、内 F1/2 で満値)、その磁場で光子を出す。
SAD の F1 と同じ形で、変換した格子では fint·hgap = (F1+FB1)/12 なので、SAD の `tbend` が使う長さ (F1+FB1、`tffs.f`) と一致する。

- 磁石の中では、局所の g のうち双極の分だけを立ち上がりに合わせて小さくする。外では、その磁石の立ち上がりの磁場だけで出す
  (そこにある要素自身の放射は、その要素の回で別に出る)
- 光子の数は変わらず、∫g² ds が端1つあたり g²F1/6 だけ減る
- 立ち上がりの中でたまる曲げ角と、硬い端で追跡した軌道の曲げ角の差を、光子の向き (x', y') に足す (最大 gF1/8)。
  位置の差 (gF1²/48 程度) は無視する
- 端の向こうの、長さのある一番近い要素も偏向磁石なら、その端には立ち上がりを置かない (SAD の `iprev`/`inext` と同じ)。
  `fint·hgap = 0`、`fringe_type = none`、`fringe_at` がその端を除くときも置かない
- 追跡 (軌道、光学) は変えない。放射積分は、下の「放射積分の端の補正」で別に切り替える
- 放射の刻み ds は F1 より粗いことがあるので、立ち上がりの中は min(ds, F1/20) の刻みで、刻みごとの光子数を確率的に丸めて出す

既定 (F) では、修正前と同じ乱数の種で出力が1光子まで一致する (日付の行だけが違う)。
synrad3d、wall3d、photon、aperture の回帰試験は通る。

sler_1689 の衝突点のまわり、上と同じ条件で T にした結果 (余白 0.125 m で偏向磁石の外の光子を磁石に入れた)。

| まとまり | 光子数 Bmad/SAD | エネルギー Bmad/SAD | 平均エネルギー Bmad / SAD (eV) |
|---|---|---|---|
| BLC1RP | 0.996 | 1.004 | 522.6 / 518.5 |
| BLC1LP1 | 1.000 | 0.997 | 646.7 / 648.6 |
| BLCWRP | 0.999 | 0.994 | 287.1 / 288.6 |
| BLC1LP2 | 0.989 | 0.996 | 183.5 / 182.3 |
| 計 | 0.994 | 1.005 (4210 / 4190 eV) | |

偏向磁石のエネルギーは、硬い端の 1.03〜1.05 から 0.99〜1.00 になる。鉛直角の広がりは変わらない。
残る差は、QC1 のエネルギー (+2〜3%) で、端の場とは別の原因。

### 放射積分の端の補正

`bmad/modules/rad_int_common.f90` に `rad_int_bend_fringe_ramp` (論理値、既定は F) を足した。T にすると
`radiation_integrals` が、偏向磁石の端を synrad3d と同じ長さ F1 = 12·fint·hgap の直線の立ち上がりとして
放射積分を補正する。どの端に立ち上がりを置くかの判定 (`bend_fringe_ramp_info`) は synrad3d と共通。
bmad_com の項目にしなかったのは、bmad_com を変えると C++ の変換と digested ファイルまで直す必要があるため。
いまは Fortran から設定する (`rad_int_dump` の第3引数 `fringe`)。Tao や格子ファイルからは切り替えられない。

端の補正は、立ち上がりの中の積分から、硬い端の内側半分の積分を引いたもの。立ち上がりの中の g は硬い端の g に
立ち上がりの割合 r を掛けたもの、そのほかの量 (Twiss、分散) は、同じ角度だけ曲がった硬い端の点 (入口の立ち上がりの
始まりから u の点なら、端から u²/(2F1) 内側) の値を使い、8点のガウス求積で積分する。ウィグラーのように端の近くで
分散が速く変わる所では、H を端の値で一定とみなすと、LER の水平エミッタンスが 5% ずれる。

- I0 (光子数) と I1 は変わらない
- I2 (U0) は端1つあたり −F1/6·g² = −2·g²·fint·hgap。Bmad の fint·hgap の定義 (∫B(B0−B) ds / (2B0²)) から、
  g が一定なら磁場の形によらずに決まる。硬い端は有効長で曲げ角 (∫B ds) を合わせるが、∫B² ds は実際の磁場より
  多く数えるので、端を入れたほうが物理として正しい
- I3、I4、I5、I6b は磁場の形で変わり、直線の立ち上がりは近似

### 放射積分の H 関数 (I5) の修正

LER の水平エミッタンスは、放射積分の式 (1.29e-9 m) と、Bmad 自身の6次元の計算 `emit_6d` (2.06e-9 m) で大きく違っていた。
要素の組ごとに量子励起を切り分けると、IR とアークの偏向磁石は両者で一致し、差はすべてウィグラー (BW…) にあった
(放射積分 2e-12 m、6次元 7.6e-10 m)。

SAD から変換したウィグラーは、参照軌道の角度が 0 の sbend に dg (SAD の K0) を与えたもので、閉軌道が要素ごとに
±0.011 rad 振れる。Bmad の放射積分は H 関数に `etap` (= dpx/dpz) を使っていたが、この蹴りは pz によらないので
ウィグラーの中でも `etap` はほぼ 0 のままになる。光子を出しても粒子の向き x' = px/(1+pz) は変わらないので、
ベータトロン振動の跳びは −(η, dη/ds)·Δpz で、H には `deta_ds` (= etap − px) を使うのが正しい
(`emit_6d` はもともと `deta_ds` を使っている)。`bmad/modules/rad_int_common.f90` の I5a、I5b を `deta_ds` に直した。
閉軌道の角度が小さい所では、両者はほぼ同じで、結果は変わらない。

回帰試験では、この修正で radiation_test (7 件) と cesr_test (12 件) の基準値が変わったので、`output.correct` の
該当行だけを更新した。中身は次のとおり。
- radiation_test: `roll = pi/2` の偏向磁石 (磁場が鉛直で水平の分散は 0) の I5a が 3.4e-15 から 4e-31 に、
  蹴りのある四極の I5 が 10% ほど変わる。キャッシュありの I1、I4 も変わるが、これは Romberg 積分の収束判定が
  全部の積分をまとめて見ているための副作用で、キャッシュありの I1 はキャッシュなしの値 (1.666667e-7) と一致するようになった
- cesr_test: Lat1 の水平エミッタンスが −0.03%、Lat2 (閉軌道の角度が大きい) が +2.4%。ほかは収束判定の副作用
- ほかに落ちるのは、もとから落ちる fixer_test の 12 件だけ

直したあと、硬い端の放射積分のエミッタンスは `emit_6d` と合う (LER 2.056e-9 / 2.057e-9 m、HER 4.426e-9 / 4.420e-9 m)。

### SAD との比較

SAD の `Emittance[]` との比較 (Bmad は RF を切った 4D の閉軌道。SAD は格子の FSHIFT のまま)。

| | Bmad 硬い端 | Bmad 端の補正 | SAD |
|---|---|---|---|
| LER U0 (MeV) | 2.0805 | 1.8645 | 1.8547 |
| LER σE/E | 8.035e-4 | 7.723e-4 | 7.748e-4 |
| LER J_x, J_y, J_z | 1.0002, 1.0000, 1.9999 | 1.0002, 1.0000, 1.9999 | 1.0008, 1.0008, 1.9984 |
| LER ε_x (m) | 2.056e-9 | 1.880e-9 | 1.885e-9 |
| LER ε_y (m) | 1.276e-12 | 1.393e-12 | 1.332e-12 |
| HER U0 (MeV) | 2.5013 | 2.4350 | 2.4150 |
| HER σE/E | 6.419e-4 | 6.300e-4 | 6.317e-4 |
| HER ε_x (m) | 4.426e-9 | 4.428e-9 | 4.449e-9 |
| HER ε_y (m) | 1.810e-12 | 1.858e-12 | 1.870e-12 |

- 端の補正を入れると、U0 は LER で 0.5%、HER で 0.8%、エネルギーの広がりは 0.3%、水平エミッタンスは 0.3% と 0.5% で SAD と合う
- LER の鉛直エミッタンスは 5% 違う。IR のソレノイドによる結合の扱い (Bmad の放射積分は正規モードの分散、SAD は 6 次元) の差と思われる
- LER の偏向磁石の F1 は 0.1138 (ウィグラー)、0.2224、0.2456、0.2496 m で、アークの主偏向磁石には F1 が無い。
  ウィグラーの磁石は 0.22〜0.33 m と短いので、端の補正が大きい (リング全体の I5a で −18%、ほとんどがウィグラー)
- Bmad の `emit_6d` (追跡から求める6次元の計算) には端の補正は入らない
- 既定 (F) では端の補正は入らない
