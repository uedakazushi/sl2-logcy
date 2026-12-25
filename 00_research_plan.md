# SL₂ の厳密 log CY 開部分の分類

2026-12-26 / v0.134

## 研究固有の方針

[主原稿](papers/sl2-logcy.tex)が数学的な正本である。[作業指示](AGENTS.md)と本方針を入口とし、[研究ノート](01_research_notes.md)を参照する。目的は $G=\mathrm{SL}_2(\mathbb C)$ の全ての厳密 log CY 開部分の同型判定と実現条件である。指定された埋め込みの軌道は別問題とする。既存の [A 型研究稿](https://github.com/uedakazushi/toric4-mirror/blob/720dcef416cc771207f0fce44c1a989f44a099a6/papers/ak-logcy-monograph.tex) の第11–13節を出発点とする。wrapped HMS の研究は先方で続ける。

## 主結果と証明の状態

[定理51.3](papers/sections/summary.tex)に、全ての厳密な開部分の実現と抽象同型を六項に分けた完全分類の証明がある。**条件 (H) と性質 (P) は原稿中で証明し、追加の仮定から外した。** 現段階は研究草稿である。新しい比較の論理と場合分けの接続を点検したが、分類全体の独立検証、形式検証、先取性の確定は済んでいない。

- アフィン二列以外の入力は下表を参照。アフィン二列では、埋め込みを取り直してよいとき、多項式グラフの列か $\deg_tP=1$ の直線型の表示があることを (P) とする。系51.5は一覧の網羅性と (P) と全次数の $B_p\not\simeq G$ の関係を述べる。
- [命題48.646・系48.648](papers/sections/unmarked-model.tex)で $Y_h\simeq B_{h/2}$ を証明し、周囲の認識を一つにした。非零二値で $M=N=1$ の場合は二項式の分類、$M+N>2$ の場合は周囲への延長を使い分ける。例外面付きの分類から周囲の同型は復元できない。[命題48.649](papers/sections/cubic-open.tex)は三次の開部分の同型と、延長しない自己同型を扱う。
- [補題48.651–系48.654](papers/sections/quadric-cones.tex)で $r\lambda=s_\Gamma$ への退化に $L=\deg p$ 個の Harvey–Lawson 円錐点を持つ完全 Lagrange 部分集合を作る。重根も許す。非零周期により、双正則同型があれば $T^*S^3$ に移して底を覆う。
- [命題48.657](papers/sections/cone-sheaves.tex)は通常層から射と二指標を直接計算する。[補題48.658・定理48.659](papers/sections/cone-transport.tex)は全頂点を結ぶ帯に一つの基準対象を構成して (H) を証明する。[補題48.655・定理48.660](papers/sections/cone-descent.tex)で、$y^L=C\ne0$ の少なくとも二つの許される解から得る直交性が特殊化と矛盾する。これにより全ての $L\ge3$ で双正則同型も排除される。wrapped HMS と未知の同型の次数上界は使わない。
- 定理51.3第六項は二列を四つの互いに重ならない族に整理した。[系50.9](papers/sections/gaaction.tex)で埋め込みを取り直したときの原始導分の線形化も得た。指定した埋め込みを保つ問題とは区別する。

| 分類の入力 | 主な証明の所在 |
| --- | --- |
| アフィン化、単元、直線除去 | 第2–3、15–16節、[第51節](papers/sections/summary.tex) |
| 非分裂な輪型 | 第25–27節、[例外型の排除](papers/sections/exceptional-exclusion.tex) |
| 分裂な輪型の一列・二列の比較 | [束の認識](papers/sections/torsor-recognition.tex)、[軸と BV](papers/sections/axis-bv.tex)、[二列の交換](papers/sections/nonaffine-iso.tex) |
| 多項式グラフと直線型 | [第45節](papers/sections/rows.tex)、第46–47節、[定理48.77](papers/sections/line-bv.tex)、[系48.83](papers/sections/polyrow-recognition.tex) |
| 有限端の非零二値と零を含む場合 | [延長](papers/sections/two-value-extension.tex)、[レンズ空間](papers/sections/lens-sheaf.tex)、[零上の分離](papers/sections/zero-separation.tex)、[三次表示](papers/sections/plane-gap.tex) |

## 公表に向けた優先順位

1. **最優先で定理48.659–660を独立に検証する。** [ノート冒頭](01_research_notes.md)に比較の検査箇所を置いた。特に佐藤の三角の第一項の消滅、同じ圏の層での内部射、帯の厚み付けとファイバー偏極、特殊化の一様な弦の条件を別々に追う。併せて退化の非零周期と移送を確認する。比較に破綻があれば (B)・(P) と分類の網羅性を再び条件付きにし、証明が生きる範囲を特定する。
2. **分類の論理を監査する。** 系48.648から逆に、[非零二値の延長](papers/sections/two-value-extension.tex)、[レンズ空間の障害](papers/sections/lens-sheaf.tex)、零上の交換と除外を点検する。定理51.3の六項について必要性・実現・同型判定・族の重なりの四点を確認する。第25–31節、整数係数の特殊化、外部稿の引用仮定も照合する。
3. **公表単位を決める。** 周囲の非同型には分類と独立の内容がある。依存を確定し、比較の文献と先取性を調べる。第48節の[固定点の次数法](papers/sections/line-fixed.tex)はこの分類の証明には使わない。個別列挙を増やさず、証明資産を保持し、一般に意味のある評価と仮想的な同型に固有の条件を区別する。

## 周囲を固定した分類と内在的認識

本稿では SL₂ の開部分の網羅と、標準形の間の抽象同型が周囲に延長する条件を扱う。第44節では [周囲そのものの特徴付け](papers/sections/characterization.tex) と、[開部分の不変量による判定](papers/sections/intrinsic-open.tex) を区別する。単元射が標準的な充填を与えても、任意の指定された充填との同型は別に調べる。

- [D₄ 分類稿](https://github.com/uedakazushi/d4-logcy/blob/main/papers/d4-logcy.tex) v0.3 の第6–8節を第18・25–27節に適用する。定理27.1の独立検証では局所欠損和の上界一と、消える平方項があるときの水平面の節点を確かめる。内在的判定・種数二の二系列・導手の検討は同稿の第2–4・9–11節にある。
- [楕円境界分類稿](https://github.com/uedakazushi/elliptic-logcy/blob/main/papers/elliptic-logcy.tex) v0.3 の命題3.1、補題4.1、命題5.1を第11–14節に適用する。固定した素因子の付値、零ファイバー、SL₂ の座標の復元、同型の延長を本稿で確認する。無限遠の仮定は特異な零ファイバーの排除に先立って適用可能かを区別する。

## 共通の研究原則と保存許可

- 数学的重要性、新規性、理解、応用、正確性、実現可能性で方針を見直す。変更理由と元の課題の達成範囲を現行方針に残す。証明、仮定付きの結果、未完成、予想、計算を区別する。誤りがあれば依存する結果、要約と hub も訂正する。
- 論文は日本語 LuaLaTeX で、一次文献・適用仮定・貢献を明示し、十分な証明を適切な箇所に統合する。ノートは再開に有用な着想、障害、反例、検算に限る。詳細な作業履歴、旧稿、再生成できる出力を集めず、必要な証明・入力・再現資産を保持する。
- この公開 repo の main が正本。日付と版を合わせて原稿・ノート・方針・README・再現手順と参照を点検する。節目および長時間作業の15〜30分ごとを目安に、追加承諾なしで通常コミットを main に反映する。並行変更を保持し、force push、Actions の追加・起動はしない。生成 PDF を追跡せず、緊急保存または別途の依頼を除き Library に複製しない。既存資料を無断で削除しない。
- 保存後に [research-hub](https://github.com/uedakazushi/research-hub) の最新状態を読み、概要・主張の確実性・核心・次手・依存・再開先・実確認日を通常コミットで更新する。原稿の存在、論理検証、計算、形式検証、組版、本 repo と hub への反映を別々に確認する。
