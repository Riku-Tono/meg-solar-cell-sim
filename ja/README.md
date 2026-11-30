# MEG太陽電池のAM1.5G数値シミュレーション

[English README](../README.md) · [再現用 ZIP](../zip/meg-solar-cell-sim-repro.zip?raw=true)

同一バンドギャップの通常型に対して、多重励起子生成（MEG）で増える短絡電流が、開放電圧とフィルファクターの低下を補える条件を求める。全ての図と表は再生成できる。[実装前の研究設計](../repro/research-design.md)

PbSe量子ドットとナノロッドの6条件について、実測EQEと光学モデルをAM1.5Gで積分し、出力改善に必要な閾値・追加対回収・電圧×FFを求めた。実在材料の図と表は `python -m meg_sim.materials` で再生成できる。 [実在材料との照合](../repro/materials-study.md)

PbSeナノロッドの3条件について、短絡のMEG生成と電荷移動を速度方程式で比較した。分光情報から同定できる速度の組、5%と10%の電圧×FF損失を補う条件、材料開発の改善順位は `python -m meg_sim.kinetics` で再計算できる。 [ナノロッドの速度モデルと改善優先順位](../repro/kinetics-study.md)

Davisの明暗J–Vを等価回路で比較し、速度モデルによる追加電流を明J–Vへ接続した。0.80 eVセルのPCE目標1.61%・2.52%と、0.95 eV・1.05 eVを含む各モデルの比較は `python -m meg_sim.davis_jv` で再計算できる。 [明暗J–Vと絶対PCEの改善条件](../repro/davis-jv-study.md)

0.80 eVセルについて、MEG生成確率・各段の抽出時間・$V_{\rm oc}FF$ を同時に走査した。1.61%と2.52%の目標領域、相互依存と不確実性の影響、改善順位の逆転境界は `python -m meg_sim.three_axis` で再生成できる。 [三軸交差解析](../repro/three-axis-study.md)

Davisの公開明暗J–Vと補足対照から損失候補を絞り、ZnO界面とPbSe膜の処理報告を0.80 eVセルへ条件付きで反映した。損失診断は `python -m meg_sim.loss_diagnostics`、仮想J–Vと感度解析は `python -m meg_sim.virtual_treatments` で再現できる。 [公開実験に基づく損失診断と仮想改質](../repro/loss-intervention-study.md)

ZnO伝導帯端、界面トラップ、PbSe膜欠陥、局所移動を結び、開放電圧と抽出の競合およびMEGあり・なしの目標領域を求めた。`python -m meg_sim.band_tradeoff` で再生成できる。 [帯端と抽出のトレードオフ](../repro/band-tradeoff-study.md)

## 理想モデルの再現

ASTM G173-03のAM1.5G Global Tiltを積分した入射電力は **1000.370656 W/m²**。セル温度300 K、前面から1半球に放射、完全背面反射、ギャップ以上での完全吸収・完全回収を仮定した。整数 $m$ 対を生成する光子帯域は、放射の逆過程でも1光子あたり $m$ 対を失うとし、放射の化学ポテンシャルを $mqV$ とした。同温度の周囲からの入射熱放射を含む。最大20対の計算ではこのギャップ範囲で太陽光による生成は最大8対で、暗時の放射項は12対に変えても収束した。[NLRの基準スペクトル](https://www.nlr.gov/grid/solar-resource/spectra-am1.5) · [理想MEGの詳細釣り合い](https://www.mdpi.com/2076-3417/10/16/5558)

| モデル | 0.001 eV刻みでの最適ギャップ | 最大PCEの再計算 | 目標値 | 同一ギャップ 1.100 eVのPCE | 同一ギャップの短絡電流密度 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 通常型 | 1.336 eV | 33.6926% | 33.69% | 32.9025% | 44.2299 mA/cm² |
| 理想MEG、最大2対 | 0.947 eV | 41.9427% | 41.94% | 41.0975% | 54.8496 mA/cm² |
| 理想MEG、多対 | 0.698 eV | 44.4083% | 44.41% | 41.7326% | 55.6696 mA/cm² |

目標値は前回の予備計算の丸め値。原著は通常型33.7%、理想多対44.4%を報告し、先行報告の最大2対の値は約42.0%。298.15 K・両面放射に変更した通常型では、1.337 eVで **33.1627%** となり、Rühleの33.16%とも一致した。[Hanna & Nozik](https://research-hub.nlr.gov/en/publications/solar-conversion-efficiency-of-photovoltaic-and-photoelectrolysis-2/) · [最大2対の先行報告、図2](https://digital.library.unt.edu/ark:/67531/metadc891558/m2/1/high_res_d/882797.pdf) · [Rühle](https://doi.org/10.1016/j.solener.2016.02.015)

## 簡易モデルの勝敗境界

通常型とMEG型の両方で、ギャップ以上の光をすべて吸収し、第1対をすべて回収すると置く。MEG型では、閾値 $E_{\rm th}=rE_g$（$r\ge 2$）以上の光子が確率 $p$ で第2対を作り、その対を確率 $c$ で回収する。$A_r=N(E\ge rE_g)/N(E\ge E_g)$ は上記スペクトルで積分した対象光子の割合。通常型に対する相対短絡電流増加 $g$、相対最大出力変化、同点となる低下率は次式で与えられる。$\delta$ は $V_{\rm oc}\times FF$ の**外部から指定する相対低下率**。

$$
g=A_r p c,\qquad
\frac{P_{\max,\rm MEG}}{P_{\max,\rm ref}}-1=(1+g)(1-\delta)-1,\qquad
\delta_{\rm equal}=\frac{g}{1+g}.
$$

次の比較は $E_g=1.100$ eV、追加生成確率70%、外部低下率5%。正の出力変化がMEGの勝ちを表す。

| MEG閾値 | 最大出力変化、回収50% | 最大出力変化、回収100% | 同点に必要な追加対の回収率 |
| --- | ---: | ---: | ---: |
| $2.0E_g$ | +2.98% | +10.97% | 31.31% |
| $2.5E_g$ | −2.35% | +0.30% | 94.36% |
| $3.0E_g$ | −4.38% | −3.77% | 実現可能な範囲外 |

$2.5E_g$ では、回収100%でも許容できる $V_{\rm oc}\times FF$ の低下は **5.283%**、回収50%では **2.713%**。この簡易モデルでは $p$ と $c$ は積として効く。両者の物理的な改善余地を評価するには、別々の測定や速度モデルが必要になる。

- [閾値・電圧×FF低下率の勝敗ヒートマップ](../repro/results/threshold_vs_loss.png)。実線が同点で、下側がMEGの勝ち。3パネルに生成確率と回収率の組み合わせを表示する。
- [生成確率・回収率と許容損失の等高線図](../repro/results/generation_vs_collection.png)。各曲線の数値は、同点になる $V_{\rm oc}\times FF$ の相対低下率。等高線はその閾値で到達できる水準だけを表示する。

## 検証結果

**31項目すべて合格**。[検証の数値と許容誤差](../repro/results/validation.json)

| 確認項目 | 結果 |
| --- | --- |
| エネルギー保存 | 単色光で各閾値の直前・直上の生成対数と、光子のエネルギー上限を確認。太陽光の入射電力を、ギャップ未満の電力、生成した対のバンド端エネルギー、生成時の熱緩和へ配分した残差は最大 $1.14\times10^{-13}$ W/m²。 |
| 単位と積分境界 | nm軸と独立したeV軸での光子束積分の相対差は最大 $8.88\times10^{-16}$。閾値が波長メッシュの途中にある場合は、その位置で積分区間を分割する。電流は内部でA/m²、CSVではmA/cm²に換算する。 |
| 数値収束 | 放射積分のBose級数と適応求積の相対差は最大 $8.87\times10^{-11}$。太陽光子束の補間方式を変えたときのPCE差は最大 $8.02\times10^{-6}$ パーセントポイント。最適ギャップ近傍の格子幅を1 meVから0.25 meVへ細分したとき、最大PCEの変化は0.00067パーセントポイント以下。 |
| MEGなしの極限 | 理想モデルは最大1対で通常型。簡易モデルは生成確率ゼロ、回収率ゼロ、または閾値以上の光子ゼロで電流増加ゼロ。外部低下率もゼロなら通常型と同出力。暗所・無バイアスの正味電流はゼロ。 |

## 仮定と適用範囲

[`meg_sim/ideal.py`](../repro/meg_sim/ideal.py) は放射項から電流–電圧曲線と最大出力を計算する。[`meg_sim/loss.py`](../repro/meg_sim/loss.py) は同一ギャップの通常型を基準に、追加対の短絡電流と外部指定の $\delta$ を組み合わせる。簡易モデルの電圧・FFは個別に予測できず、吸収と第1対の回収は双方で同一、追加生成確率と追加回収率は閾値上で一定としている。時間分解測定、電荷輸送、非放射再結合などから $\delta$ を求めるモデルと実測校正は、研究設計の後段に当たる。

## 再実行

リポジトリをクローンした場合は [`repro/`](../repro/) で PowerShell を開く。[再現用 ZIP](../zip/meg-solar-cell-sim-repro.zip?raw=true) を使う場合は、展開先で `requirements.txt` があるフォルダを開いて実行する。検証時のPythonは3.13.17。依存パッケージの実行時バージョンは検証JSONに記録される。

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -m meg_sim
.\.venv\Scripts\python.exe -m meg_sim --verify-only
```

`--gap 0.70 --output-dir results-0.70` で同一ギャップ比較と勝敗図のギャップを変更できる。理想効率の検証に使うギャップ走査は0.50–1.60 eV。`--spectrum` には同じG173-03のZIPや展開済みCSVを指定できる。

- [理想効率の再現値](../repro/results/ideal_benchmarks.csv) · [全ギャップの走査](../repro/results/ideal_scan.csv) · [同一ギャップの比較](../repro/results/same_gap.csv)
- [勝敗境界の数表](../repro/results/loss_boundary.csv) · [閾値と回収率の例](../repro/results/loss_examples.csv)。`break_even_extra_collection` は割合で、1を超えると実現可能範囲外、`inf` は追加電流を得られない条件で正の補償が必要な場合。

スペクトルは米国エネルギー省、National Laboratory of the Rockies、Alliance for Energy Innovationの公開データを使用した。[取得元](https://www.nlr.gov/grid/solar-resource/spectra-am1.5) · [付属のデータ利用条件](../repro/data/NLR-data-notice.txt)
