# $S^3\times S^3$ 上の正則体積形式と変形

2026-12-29 / v1.26　[研究方針](research/PLAN.md)・[研究ノート](research/NOTES.md)・[作業指示](AGENTS.md)・[文献](papers/references.bib)

正則な標準束が自明な $M_1$ の双正則同型類と変形同値類を分類する。$M_1=S^3\times S^3$、$M_N=\#_N(S^3\times S^3)$ とする。問題 C は $M_1$ 上で標準束自明かつ $\partial\bar\partial$ 補題を満たす複素構造の存在問題である。 代数次元が正の既知の例は問題 C の解にはならない。構成稿の公表、正の代数次元の完全分類、代数次元零での存在問題を独立の課題として進める。

| 課題別の開始指示とノート | 最初の目標 | 主な編集先 |
| --- | --- | --- |
| [2　構成と剛性](research/tasks/construction.md) | 平行移動の階数を達成する例の変形と加法型の直線束 | [構成稿](papers/s3xs3.tex) §§1–9・[巡回被覆稿](papers/additive-fibres.tex) |
| [3　正の代数次元](research/tasks/positive-dimension.md) | 全ての台が既約な場合の大域実現と非存在 | [既約台](papers/sections/irreducible-fibres.tex)・[横断曲線の商](papers/sections/multiple-critical.tex)・[臨界スキーム](papers/sections/critical-algebra.tex)・[剛性](papers/sections/reduced-rigidity.tex) |
| [4　代数次元零](research/tasks/zero-dimension.md) | balanced 計量の変分と一次変形の非消滅 | [体積枠束・曲率・一次変形](papers/sections/zero-dimension-fields.tex) |

## 論文

[主稿 s3xs3.tex](papers/s3xs3.tex) は正則三形式の構成と剛性の論文である。[固定商稿 elliptic-quotients.tex](papers/elliptic-quotients.tex) は可約なファイバーがある場合の35の虚数乗法体を全て実現し、節点型の二重ファイバーを構成する。[二重・三重稿 double-fibres.tex](papers/double-fibres.tex) は可約な値と滑らかな台の二重が共存する場合を分類し、対合による商の解消を決める。[可約二重稿 star-doubles.tex](papers/star-doubles.tex) は重複度 $(2,2)$ で台が単純正規交叉のときの分類から、可約な値がある場合の底上の対合を決定する。[正規交叉模型稿 folded-cycles.tex](papers/folded-cycles.tex) は階数一の冪単退化で標識つき模型を巡回列で分類し、重複度 $(2,2)$ で自己交叉をもつ場合を決定する。[節点・多重稿 mixed-fibres.tex](papers/mixed-fibres.tex) は被約正規交叉の可約な値と既約台の多重が共存する場合、整数分裂を示し同型類を決める。[巡回被覆稿 additive-fibres.tex](papers/additive-fibres.tex) は加法型の可約な値から被覆上の楕円曲面を復元し、可約な値をもつ場合全体の分類を第17節にまとめる。[全切断環稿 section-rings.tex](papers/section-rings.tex) は Picard 群の各次数の切断数から環を復元し、可約な場合に同じ環をもつ双有理型の個数を決める。[一次コホモロジー稿 cohomology-jumps.tex](papers/cohomology-jumps.tex) は被約正規交叉の可約なファイバーがあれば、全直線束の零次と一次の次元から複素構造を復元する。[対合商稿 involution-quotients.tex](papers/involution-quotients.tex) は底を動かす対合の固定曲線と法束を決め、底を固定する場合も含めて商の解消の双有理型から元の複素構造を復元する。[半安定稿 semistable.tex](papers/semistable.tex) は被約正規交叉で可約な値をもつ場合の同型類を記述し、固定商の同型類を決める。[有効半群稿 effective-semigroups.tex](papers/effective-semigroups.tex) はこの分類を用いて半群を指定したときの個数の上限52を決め、各合同類の上限と有界な高さでの例外を求める。[相対周期稿 cusp-periods.tex](papers/cusp-periods.tex) は楕円 K3 曲面上で六つの相対周期を計算する。三次元の構成から独立に検証できる定理1.1と、構成稿の定理9.12・系9.15への応用（定理1.2）を分けた。[分類稿 classification.tex](papers/classification.tex) は $b_2=0$ の三次元多様体を扱い、接触形式、非剛な変形族、実 Reeb 流を含む。分類稿は [特殊化の第I部 v1.0](https://github.com/uedakazushi/algebraic-specialization/blob/42c38704e1b5980bd4a1b4859465097393d25d08/papers/algebraic-specialization.tex) の続編として第9節から始める。第I部の定理8.7の正規性・有理特異点・相対次元二の仮定と証明中の対数計量の評価を参照する。[位相の短稿 brauer-index.tex](papers/brauer-index.tex) は六次元の Brauer 類の実現次数を扱い、構成稿の命題11.2で用いる。

## 標準束が正則に自明な $S^3\times S^3$

[構成稿の定理 1.1](papers/s3xs3.tex) で $I_{19}+5I_1$ 型の楕円 K3 曲面から代数次元一の構造を無限個構成する。全空間は単連結で整数第二ホモロジーが零。特異値も含め底の上で局所的に同じ族にできる。有効因子があるため問題 C の条件は満たさない。

**局所同型類の分類**　[構成稿 9.3–9.8](papers/sections/translation-twists.tex) で固定した局所同型類のうち全空間が球面の積となるものは、双有理型を除いて整数一つで尽くされる。基底と充填も動かすと、二つの Hopf 成分の直線束から得られる周期は $(1+i\sqrt{19})/2$ のモジュラー群軌道を動く。各点の逆像は18個か19個で、実 K3 曲面上の相対周期の評価から両方の個数が無限回現れる。これは可約な値が幅19にある系列の個数である。

**内在的な判定と分類**　$K_X$ 自明、整数 $H^2=H^4=0$、$a(X)>0$ の下で、代数的簡約のファイバーの $H_1$ の捩れの位数の最大値は19以下。[構成稿 定理9.9](papers/sections/i19-recognition.tex) は等号と上の系列を同値にする。さらに可約ファイバーをもち固定商の虚数乗法体が $\mathbf Q(\sqrt{-19})$ となる範囲を、定理9.12で相対周期により分類した。幅一で可約となる場合は、幅19での非分裂格子に対して巡回商を作る。この場合も標準積であり、全ファイバーの $H_1$ に捩れがない。[命題9.13・系9.14](papers/sections/real-cusp.tex) は実の幅一で実現し、両系列を合わせて無限個の周期に少なくとも20例を与える。[系9.15](papers/sections/i19-recognition.tex) は有効直線束の半群だけでこの範囲を判定する。Picard 群の複素線形座標で $\mathbf Z_{\ge0}(1+\tau)+\mathbf Z_{\ge0}(-\tau)$ となる半群を指定すると、上の軌道の各 $\tau$ に対し18個以上24個以下である。9.9以降は分類稿 §§9–10 を用いる。新しい証明は研究草稿であり形式化はしていない。

**三十五の虚二次体**　[固定商稿 定理1.1–1.2・系1.3](papers/elliptic-quotients.tex)。可約なファイバーがある場合の固定楕円曲線商の虚数乗法体はちょうど35種類。各体で商の同型類も一つ固定して無限個の双有理型が得られる。$\mathbf Q(\sqrt{-2}),\mathbf Q(\sqrt{-26})$ では節点型の二重ファイバーを構成した。実現は構成稿 §§2–6 の方法を拡張したもので、上界と局所剛性には分類稿を使う。体のリストと局所・大域の証明を点検した研究草稿で、固定商の全同型類の決定は残る。

**滑らかな台の二重と可約な値**　[二重・三重稿 定理1.1–1.2、7.1、10.1・系10.2](papers/double-fibres.tex)。$K_X$ 自明で正の代数次元の $M_1$ で両者が共存すると、核は島田–張 No. 323 の $I_0^*,IV^*,II^*$ となる。無限巡回被覆から $II^*$ の部分収縮を復元する。双正則同型類と双有理型が一致し、拡大 $E_8$ 図の二頂点16組と同時符号を除いた格子基底で分類される。全組が無限に実現し、固定商の周期は $i\sqrt3$。同じ有効半群に高々3例で、重複度 $\{3,4\}$ で達する。自己同型群は位数二で、対合の固定曲線は $j=0$ の楕円曲線一本。商を解消すると $K$ 自明な $(S^2\times S^4) \mathbin{\#} 2(S^3\times S^3)$ が得られる。証明は研究草稿、有限な図と整数条件を検算した。

**底を固定する対合**　[可約二重稿 定理1.1–1.2、3.1、5.1、7.1・系8.1](papers/star-doubles.tex)。$M_1$、$K_X$ 自明、$a>0$ で可約な値があるとき、底を固定する非自明な自己同型が存在するのは、上の滑らかな台の二重があるか、可約な台が単純正規交叉で重複度 $(2,2)$ のときに限り、その両方で実現する。いずれも全自己同型群が位数二で、固定集合は空または楕円曲線一本。後者の可約二重型で核の K3 は94同型類、固定商は62同型類で、同じ有効半群に最大10例。半安定型との合併では固定商414同型類、同じ有効半群に最大62例である。証明は研究草稿。周回の積、格子と外積を整数で検算し、島田・張の表と100件を照合した。

**正規交叉模型と枝の交換**　[正規交叉模型稿 定理1.1、命題1.2、系1.3、定理1.4・5.3・8.1](papers/folded-cycles.tex)。二次元トーラスの円板上の階数一の冪単退化で、体積形式を保つ被約正規交叉模型を原始格子ベクトルの巡回列で分類する。偏極は仮定しない。周期から定まる実加法群が稠密なら、同じ穿孔族のまま中心の成分数をいくらでも大きくできる。$M_1$、$K_X$ 自明、$a>0$ の可約な値で重複度 $(2,2)$ の正規交叉が単純でない場合、二枚被覆での三角形を構成し、四角形を整数第二ホモロジーで排除した。核の K3 は92同型類、固定商は48同型類。単純な場合と半安定型を合わせると固定商420同型類、同じ有効半群に最大63の双有理型。証明は研究草稿で、整数格子・外積・個数を検算した。

**被約正規交叉の可約な値と他の多重**　[節点・多重稿 定理1.1–1.2・5.2・9.1、命題4.1・7.1・8.1](papers/mixed-fibres.tex)。$M_1$、$K_X$ 自明、$a>0$ で、可約な値が被約正規交叉なら、他の値の重複度を問わずそこでの一次の局所系は整数分裂する。非被約な値がある場合、節点型二重のみ、滑らかな台の三重のみ、両方に分かれ、許容される値つきの核の K3 は順に108、117、8組。固定商は重複を除き128同型類。三場合で同じ有効半群をもつ双有理型の最大個数は順に14、24、8。各固定商と第二列の合同類で上限が達せられ、高さ $10^{16}$ 以下の例外方向は順に8、19、0通り。半安定型と合わせて459同型類、重複度 $(2,2)$ の正規交叉も加えて479同型類。いずれも乗法環の判別式は133種、虚二次体は35種。後者の範囲で同じ有効半群に最大63例。研究草稿であり、整数外積は2,606通り検算した。

**可約な値をもつ場合の分類**　[巡回被覆稿 定理1.4・16.1、系17.1](papers/additive-fibres.tex)。$K_X\simeq\mathcal O_X$、$a(X)>0$ の $M_1$ で代数的簡約に可約ファイバーがあれば、第17節の八場合で双正則同型類と双有理型が決まる。全例が局所剛。連結核をもつ固定楕円曲線商は503同型類、乗法環の判別式は133種、虚二次体は35種。各固定商で無限個の双有理型がある。Picard 群の複素線形同型まで有効半群を固定すると最大293個で、$\mathbf Z_{\ge0}(-i)+\mathbf Z_{\ge0}(1+3i)$ で達する。全自己同型群の位数は一か二で、底を動かす対合は半安定な三つの標識に限る。証明は研究草稿。可約な値がない場合や変形同値の全分類は残る。

**可約な加法型と巡回被覆**　[巡回被覆稿 定理1.1–1.3・4.1・7.1・12.1、命題3.1](papers/additive-fibres.tex)。$M_1$、$K_X$ 自明、$a>0$ で、加法型の可約な端を局所無限巡回被覆上の楕円曲面と整数指数で調べる。核の $II^*$ 型で $j$ が非定数なら、楕円 K3 は22同型類、固定商は17同型類。拡大 $E_8$ 図の16組に加え、二枚被覆で $(6,4),(6,2)$、三枚被覆で $(6,3)$ が実現する。同じ有効半群の双有理型はこの型で最大152個、正規交叉の上記範囲を合わせると最大215個。さらに $IV^*,III^*$ 型の束の根、成分の巡回置換を決定。固定商は51、52同型類。$I_N^*$ 型で重複度が互いに素の場合は固定商136同型類。第二ホモロジーの消滅には被覆の二次と境界での中心拡大を用いる。島田–張の表と19、28、30、111組を照合し、境界の交代形式309通り、法四の基底条件を満たす28856通りを検算した。

**半安定な場合の分類**　[半安定稿 定理1.1–1.2・6.1](papers/semistable.tex)。$K_X$ 自明、整数 $H^2=H^4=0$、$a(X)>0$ で、代数的簡約が全て被約正規交叉で可約な値 $y$ をもつ場合を扱う。対応する極大楕円 K3 の Mordell–Weil 群が $y$ の成分群に単射で、各非零切断が少なくとも三点で非単位成分に会うことが実現の必要十分条件。全て標準積で、双有理型と双正則同型類が一致する。特異値を指定した K3 は800同型類、固定楕円曲線商は386同型類、乗法環の判別式は122種。定理5.1で幅一での相対周期の非消滅を一様に示す。個々の基底での分類は合同式と実相対周期を使う。証明は研究草稿で、有限列挙を二通りで照合した。

**射と標準束の変形**　[射の変形稿 定理1.1–1.3・2.1、系5.1–5.3](papers/deforming-pencils.tex)。第二 Betti 数零のコンパクト複素三次元多様体で $K_X$ が自明、$a(X)>0$ なら、全ての小変形で標準束の自明性と代数次元一が保たれる。非被約な底では、体積形式、代数的簡約、非捩れ直線束の延長条件は一つの二乗零の方程式である。このような点を一つ含む滑らかな固有な族で底が被約既約なら、どの点も $\partial\bar\partial$ 補題を満たさない。研究草稿。特殊化で代数次元が落ち得るかはこの証明からは分からない。

**整数コホモロジーとホモトピー**　[平行移動稿 定理1.1–1.3・3.1、系3.3–3.4](papers/translation-ranks.tex)。$K_X$ 自明、$b_1=0$、$H^0(T_X)=0$ のコンパクト複素三次元多様体で、射影直線への正則全射のファイバーが連結で実類が零なら、この射はトーラスを一般ファイバーとする代数的簡約になる。自己同型群の整数コホモロジーへの作用の像と、恒等写像にホモトピックな部分群はともに有限。群は有限指数で自由可換であり、その階数は一次ホモロジー局所系の放物コホモロジーの階数に等しく $b_2$ 以下。固定楕円商がある場合は核の楕円 K3 曲面の成分格子を用いて $18-\operatorname{rank}R_g$。各 $0\le r\le18$ で $b_2=r$、全自己同型群が $\mathbf Z^r$ の単連結な例を得る。全て整数コホモロジーに自明に作用し、写像トーラスでの二次類の積により異なる元はホモトピックでない。

**解消の変形と無限位数の自己同型**　[解消変形稿 定理1.1–1.4・2.1](papers/resolved-deformations.tex)。以下の固定曲線をもつ対合の商の解消では倉西環は $\mathbf C\{s,t\}/(t^2,st)$。射と体積形式は $t=0$、例外因子は $s=0$ に延びる。Artin 底で直線束は $ks=tz$、$k$ は整数第一 Chern 類。被約曲線で中心を離れると Picard 群は加法群で、同じ双有理型となるのは $s$ と $-s$ に限り、この二点は同型である。中心の自己同型群が位数二なら、近くの全ての非中心ファイバーには大域正則ベクトル場がない一方、整数コホモロジーに自明に作用する無限位数の自己同型がある。研究草稿。

**対合の商とその解消**　[対合商稿 定理1.1–1.2、3.2](papers/involution-quotients.tex)。可約な値があり底を動かす対合があるとき、固定集合は三種類のうち一本の楕円曲線で、法束は自明束どうしの非分裂拡大になる。底を固定する場合も、固定曲線があれば商の解消は $(S^2\times S^4)\ \#\ 2(S^3\times S^3)$ である。この解消または自由な商の双有理型から $M_1$ 上の複素構造を復元できる。解消が非自明な自己同型をもつのは、既約なファイバーの節点に沿って固定される場合に限る。研究草稿。底の三標識の法二の式と、二因子の交換に用いる九組の四等分点を検算した。

**直線束による復元**　[一次コホモロジー稿 定理1.1・3.2・6.2](papers/cohomology-jumps.tex)。同じ $M_1$、$K_X$ 自明、$a(X)>0$ の範囲で、被約正規交叉の可約なファイバーが一つあれば、全直線束の切断数と、有効半群が生成する格子の外での一次コホモロジーの次元が複素構造を決める。比較相手にファイバーの型を仮定しない。ファイバー類を一としたとき、格子外で一次が正となる最小の正の虚部をもつ次数を一つと、高々もう一次数での次元を使う。他に多重がなければ一次について消滅の有無だけでよい。高さ制限なし。研究草稿で、既存の区間表で1,078個の標識の分離を検算した。

**全切断環と半群**　[全切断環稿 定理1.1–1.3・4.1](papers/section-rings.tex)。$K_X$ 自明、$a(X)>0$ の $M_1$ では、全直線束の切断数、Picard 群で次数づけた全切断環、ファイバー類を指定した有効半群は同値な情報を与える。可約な値があれば、同じ環に最大64個の双有理型があり、同じ半群に最大33種類の環がある。上の293例は30種類の環に分かれる。環の種類数は1–15、27–30、32、33だけで、これは高さによらない。個別の双有理型の数には合同類ごとの最良上界と高さ $10^{16}$ までの判定がある。研究草稿で、1,653入力の有限表と293例の内訳を検算した。

**有効半群あたりの個数**　[有効半群稿 定理1.1–1.2・系1.3](papers/effective-semigroups.tex)。上の半安定な場合、Picard 群の中の有効半群を複素線形同型まで固定すると双有理型は高々52個。$\tau=(1+i)/2$ で達し、正方格子でなければ最良上界は50個。各固定商で第一基底元の合同類ごとに最良上界を定め、その達成密度が $1-3\cdot10^{-23}$ を超えることを示した。高さ $10^{16}$ までは上限に達しない144形式の155方向を全て決定した。三価グラフから複素区間を計算し、整数関係を有限範囲で検査する。無理性や全高さでの例外の決定は残る。

**二十四個の実現**　[相対周期稿 定理1.1–1.2](papers/cusp-periods.tex)。$\tau_0=(1+i\sqrt{19})/2$ とし $\tau=(c+d\tau_0)/(a+b\tau_0)$、$ad-bc=1$ と書く。非実の四点も含めて消滅円の積分を評価し、$\max(|a|,|b|)\le 10^{14}$ なら $2a+b=0$ で22個、他は24個と決めた。例えば全ての整数 $k$ で $k-1/\tau_0$ なら24個。整数平行移動を除きこの高さ順で数えると24個となる自然密度は $1-10^{-26}$ より大きい。全ての高さでの整数関係や無理性は未決。定理1.1の [区間と整数関係の証明書](scripts/cusp_periods.py) は Python の整数演算で検査できる。

**存在の新規性**　[文献比較](research/tasks/construction.md#標準束自明な一個の積についての文献判定) と構成稿 §1 を参照。標準束が正則に自明な一個の積の先行例は確認できていない。通常の Clemens 型平滑化は $b_3\ge4$、既知の同じ積上のトーラス族は標準束が非自明。単連結な三次元多様体上の大域正則接触形式には K3 上の主楕円束に先例があり、$b_2=20$ である。優先権は未確定。

**[Lean 形式化](https://github.com/uedakazushi/s3xs3-lean)**　専用リポジトリ v1.0 は標準積での存在一例について形式検証完了を報告。[目標](https://github.com/uedakazushi/s3xs3-lean/blob/main/S3xS3/Statement.lean) と [最終定理](https://github.com/uedakazushi/s3xs3-lean/blob/main/Bridge/Final.lean) を照合した。この検証は無限性、倉西環や本稿の他の結論には及ばない。

構成稿の定理 1.2 で $h^1(T_X)=h^2(T_X)=1$、倉西局所環は $\mathbf C\{t\}/(t^2)$。唯一の一次変形方向は正則体積形式を失い、二次に延びない。[定理 8.3・系 8.4](papers/sections/infinitesimal-picard.tex) で有限基本群の構成例について全 Artin 底上の直線束を決定し、中心で自明な普遍直線束のコホモロジーを計算した。球面の積では非自明な一次変形に延びる直線束は自明束だけである。系 1.3 では異なる二例は特異ファイバーを許しても同一の既約な底上の固有平坦族にファイバーとして共存できない。Reid §8 は大きな $N$ と Moishezon 空間の変形を考えるため、原問は残る。

定理 1.4–1.5・系 1.6 では正規で標準因子が捩れの双有理型モデルの一意性を示し、任意の正整数 $r,d$ に対して $\pi_1=\mathbf Z/d$、$H_2=\mathbf Z/r$、$b_3=2$ の例を得る。自己同型群は位数 $r$ の自由に作用する巡回群。$r=d=1$ が上の球面の積である。

**支配的写像の決定**　定理 1.7 は正規連結で標準因子が捩れのコンパクト複素三次元空間からこれらの例への支配的有理型写像が全て有限エタールであることを示す。単連結な例を標的とすれば全て同型。系 1.8 で例の間の有理型写像を全て記述した。定理 1.9 では異なる被覆が有理コホモロジーに与える引き戻しは同じだが、整数三次では全て異なる。自己同型群の生成元 $a$ について $(a^*-1)H^3=\operatorname{Tor}H^3$ となる。

**大域剛性**　[構成稿 §12](papers/sections/normal-limits.tex) の定理 1.10 は穿孔円板上でファイバーが全て一つの構成例に同型なら、中心が正規である限り中心もその例に同型であることを示す。従って異なる二例を別々の族で共通の正規な中心に特殊化できない。全ファイバーが正規で底が連結被約なら一例を含むだけで有限エタール基底変換後に積となる。系 1.11 は全ての連結有限エタール被覆の大域剛性を与える。[定理 13.1](papers/sections/integral-limits.tex) で中心・各ファイバーの条件を既約被約まで弱めた。命題 13.2 は任意の中心で、基底変換なしに全空間の解消上で有効直線束を延ばす。定理 13.3 は穿孔部が積となる最小基底変換後の正規化で、全体積を担い一般のトーラスと双有理な切片をもつ成分を一意に指定する。基底変換前の正規化でその像の重複度は穿孔部のモノドロミーの位数に等しい。

**位相的 Brauer 類**　[位相の短稿](papers/brauer-index.tex) は構成稿の捩れ群から生じた問題を閉向き付け可能滑らか六次元多様体一般で扱う。定理 1.1 で指数が最小実現次数となることを証明した。例 2.3 は第四 Postnikov 段階の持ち上げの一意性に対する反例。構成稿の命題 11.2 では、構成例で位数 $s$ の類を次数 $s$ で実現し、自己同型群の位数 $k$ の部分群について同変な代表をもつ条件を $ks\mid r$ と決める。正則な Azumaya 代数での実現は未解決。

[分類稿 §10](papers/classification.tex) は $b_2=0$、標準束自明で、滑らかな曲線への連結ファイバーの正則全射をもち全ファイバーが被約正規交叉の三次元多様体を扱う。$b_3=2$ が従い、可約な値があれば常に七本の臨界曲線と長さ二の倉西局所環をもつ。可約性にかかわらず正規で標準因子が捩れのモデルは一意であり、局所剛性・大域剛性・大域ベクトル場の消滅は同値（構成稿定理 12.6、分類稿定理 10.8・10.15）。

**球面の積上の正則接触形式**　[分類稿定理 11.1](papers/sections/contact-sphere.tex) で、$S^3\times S^3$ 上に大域正則一形式 $\eta$ が $\eta\wedge d\eta\ne0$ を至る所で満たす複素構造を、双有理型同値を除いて非可算個構成した。三つの放物変換から六点に退化するトーラス族を作る。全てのファイバーが既約で、一次ホモロジーの不変部分の次元は $c=1$。構成稿の剛な構成とは異なり、倉西空間の被約化は滑らかな二次元である。

[分類稿定理 10.16–命題 10.19](papers/sections/contact-pencils.tex) により、平行移動で貼り替えた直線のただ一点に接触形式がある。$c=1$ ではその点の倉西局所環は $\mathbf C\{s,t,z\}/(z^2,tz)$、他は滑らかな二次元芽で、双有理型同値は高々符号による。同じ位相型での新しい変形だが、小変形は全て曲線への射を保つため問題 C は残る。同じ族で、非自明な直線束・冪単束が正則接続をもつのは接触曲線の外に限り、その接続は一意で非平坦となる。Frölicher スペクトル系列の退化頁も曲線上の第二頁から外の第三頁に変わる（定理 11.4・系 11.5）。整数格子と全標数での不変部分は Python 3 と SymPy で [scripts/contact_sphere.py](scripts/contact_sphere.py) を実行して検算できる。

**非剛な族の分離**　分類稿定理 11.8 は、互いに素な奇数 $m$ と偶数 $k$（$5\le m<k$）ごとに上述の二変数族を与える。異なる組の点を一つの既約被約な底上の固有平坦族に入れることはできない。どの正規なファイバーでも代数次元は一以上。[分類稿定理 12.1](papers/sections/contact-specialization.tex) では任意の固有滑らかな正則族の有限鎖でも異なる組は変形非同値であることを示した。各変形同値類で標準束自明、代数次元一、六点と整数局所系、倉西被約芽の滑らかさと次元二を保つ。系 12.5 は全てのコンパクト複素曲面への支配的有理型写像を排除する。定理 11.6 では Reeb 葉が楕円曲線となる正則値が可算稠密で、ほとんど全ての正則値では各葉がトーラスに稠密となる。定理 11.9 は固定した倉西族で中心が自明な束・接続の形式変形を決定し、命題 11.10 は束の分類を冪単な中心へ広げる。

**同じ組の中の分類**　[分類稿定理 13.1](papers/sections/contact-moduli.tex) で、各変形同値類の同型類は円環 $\mathcal D/4\mathbf Z$ と複素直線の積で記述される。$\mathcal D$ は上半球の三つの端の値から決まる水平な帯で、直線の原点が接触点。各自己同型群は $\mathbf C^*$。定理 13.3 は非被約な底上の族と同型も決定する。円環と直線の積に $z^2=\lambda z=0$ を課した方向を加えた空間への写像と、底の正則直線束の組に対応する。系 13.4 により、一つの変形同値類も可算個の準射影底で尽くせない。

**特異ファイバーを許す族**　[分類稿定理 14.1・系 14.4](papers/sections/contact-limits.tex) では、固有平坦な延長が一つでもあれば、穿孔円板上の二座標は両方とも正則に延びる。中心は可約・非被約でもよい。従ってコンパクトな既約被約の底では、この変形同値類の一点を含めば滑らかなファイバーは全て同型。定理 14.5–14.6 は、同型類が動く場合を含め、中心が既約被約なら元の族自身が滑らかになることを示す。系 14.7 により、全ファイバーが既約被約な固有平坦族まで許しても、この変形同値類から他へは移れない。

**多重ファイバー**　全空間が正規で中心の台が既約なら、[分類稿定理 14.8](papers/sections/contact-limits.tex) は重複度 $d$ の族を自由巡回商で分類する。分類写像と $d$ を固定しても $\phi(d)$ 通りあり、中心の冪零イデアルの一次部分が指標を区別する。系 14.9 はこの条件でリーマン面上の族を分類し、コンパクトな底で全空間の標準束が自明なのは底が楕円曲線で多重ファイバーがないときに限ることを示す。[構成稿系 13.9](papers/s3xs3.tex) の剛な例では、重複度は自己同型群の位数の約数に限り、自己同型のない例では積族だけが残る。

**共通中心からの復元**　[分類稿 14.10–14.13](papers/sections/common-center.tex) は一般点で被約な全成分のうち正幾何種数の成分を一意に特定し、その双有理型から整数対と円環座標を復元する。$d$-半安定な単純正規交叉中心の全体からは平行移動の極限も決まる。[14.14・14.18](papers/sections/crossing-orders.tex) により三重交叉がなければ $d$-半安定性は不要で、三重交叉があっても次数または各二重面の直線束に関する十分条件がある。[定理 14.19](papers/sections/triple-poles.tex) では、同じ被約単純正規交叉中心 $Z$ で留数が非零の面の最低次係数の因子は有限通りで、各型が一つの極限を決める。垂直 Cartier 因子を中心の倍数で割った群は $H^2(Z,\mathbb Z)$ に同型。既約成分数を $n$、正幾何種数の成分を除いた残りの和の連結成分数を $c$ とすると $c\le b_2(Z)\le n-1$。上端は $d$-半安定と同値。$b_2=c$、$b_2\ge n-2$、$n\le4$ のいずれかなら一意である。一般に固定した中心から得る直線座標の差は高々 $\max(0,n-2-b_2)$ 個の複素数の整数結合に限られる。$b_2=n-3$ でも各二成分の空でない交叉が連結なら一意。一般の一意性は未解決。さらに任意次元で、等しい位数の交叉による中間 Betti 数の下界を得た。

**平滑化の分類と直線座標の変化**　[分類稿 14.22・14.23](papers/sections/torus-bubbles.tex) は非剛な構成例に互いに素な他成分を付けた単純正規交叉中心の平滑化を分類する。各成分は正則トーラスに沿う主束で、格子元による存在判定がある。分類写像の芽のほかに各交叉での次数と有限ジェットが必要十分。正則トーラスに一成分だけ付けても、主成分の直線座標と平滑な極限の直線座標を独立に指定できる。

**実 Reeb 流**　円商 $S^2\times S^3$ 上の実 Reeb 流は周期軌道が稠密で位相的エントロピーが零（命題 12.6・系 12.7）。[定理 15.1–15.3](papers/sections/reeb-count.tex) は接触体積が一定のまま円環の両端で双曲型閉軌道が短くなることを示し、周期 $T$ 以下の正則な周期トーラスの個数の三乗則と境界との同時極限を決定する。[定理 15.4](papers/sections/reeb-equivalence.tex) は軌道同値を整数対 $(m,k)$ で、接触形式を保つ同型を $(m,k,|\operatorname{Im}\sigma|)$ で分類する。各整数対で、三乗則の係数だけから最後の実数を復元できる。[定理 15.5–15.7](papers/sections/reeb-refinement.tex) では一つの端で周回により選んだ周期集合だけで未知の時間倍率も整数対も復元する。個数の対数項と端での極限分布も与える。

**無標識の周期集合**　[分類稿 定理 15.9](papers/sections/reeb-unmarked.tex) はこの族の全パラメータで、重複度を忘れた最小周期集合から時間倍率 $D>0$ と $(m,k,|\operatorname{Im}\sigma|)$ を決める。反復を入れてもよく、入れたかどうかも決まる。各集合と共通部分の異なる値の数を一様な $o(T^2)$ の誤差で二次項まで決定した。一つの集合の二次項は $y=0$ での鏡映の固定点に由来する。恒等・鏡映・実軌跡 $\Gamma$ 上で反復数と倍率を合わせた値を除くと、一方でも最小周期のみなら、残る共通値は任意の $\epsilon>0$ に対して $O_\epsilon(T^\epsilon)$ 個。両方で反復を許す場合、残りは空か、正の線形増大率をもつ。整数対が有限個で連続パラメータがコンパクト範囲にあれば、一様な有限上限までの厳密な値だけで判定できる。上限の具体値は未算出。整数対・倍率・反復の規約を固定し、任意の非可算個の $y$ に共通する値は実軌跡 $\Gamma$ の周期集合と一致する。これは二次の主項と $O(T\log(2T))$ の誤差をもち、整数対・倍率・反復の規約を決める。定理 15.13 は、双曲型閉軌道上の一点の近傍を通る他の閉軌道の最短周期だけで同じパラメータを復元する。以上の復元では残る値の一致は厳密に要求する。別に、ほとんど全ての比較パラメータでの近似一致も評価した。

**最小周期の間の関係**　[定理 15.14・系 15.15](papers/sections/reeb-unmarked.tex)。相異なる任意有限個の写像の同時モノドロミーを求め、鏡映まで異なる底の点で各変数に有限性を課した多項式関係を評価した。最小周期の非自明な三項等差・等比数列は $O_\epsilon(T^\epsilon)$ 個。一方、二次の頻度で現れる正の差は $y\ne0$ なら $D|y|$ の正整数倍、$y=0$ なら空。非自明な和の一致は $y=0$ なら $O_\epsilon(T^\epsilon)$ 組、$y\ne0$ なら $C_y(T/D)^5+O(T^4)$ 組で、正の係数を面積と Euler 積で与えた。

**剛な例の可約中心と平滑化**　[構成稿定理 13.4・系 13.5](papers/sections/integral-limits.tex) は全体積を担う成分の双有理型が変わる例を与える。命題 13.6 は具体的中心全体から元の充填を回復し、[定理 13.7](papers/sections/torus-projection.tex) は底の有限点の外での射影の延長と端での相対微分の対数性を示す。[定理 13.8](papers/sections/snc-smoothing.tex) では一成分が構成例である任意の二成分被約単純正規交叉中心に対し、外側のデータを固定した幅19の充填のうち平滑化で現れるものが高々一つであることを示す。全空間が特異でもよい。[構成稿 13.10–13.12](papers/sections/snc-extension.tex) は互いに素な成分を任意個付けてよく、外側のデータを指定せずに構成例の中で平滑化の一般ファイバーを決定する。

## 正則トーラス族と代数次元零の制約

**正則性と仮定の限界**　[分類稿定理 9.22](papers/sections/regular-reduction.tex) は $b_2=0$ のとき、$a=1$ なら $\kappa\ge0$ から代数的簡約の正則性を導く。$a=2$ なら正次数の正則微分形式は全て零で、解消後の一般楕円曲線の周期は一定。従って $a>0,\ p_g>0$ なら $a=p_g=1$ で定理 9.1 に帰着する。[定理 9.23](papers/sections/multiple-elliptic.tex) は $S^3\times S^3$ 上に $a=2,\ p_g=0$ で $\kappa=1,2$ の双方を構成し、$P_6=12k-11$（$k\ge1$）を得る。

**正規交叉を仮定しない変形**　$b_2=0,\ a>0,\ K_X\simeq\mathcal O_X$ で、[定理 9.24・系 9.25](papers/sections/volume-fields.tex) は $h^0(T_X)\le1,\ h^1(T_X)\ge b_3/2$ を与える。大域場があれば零点がなく、全てのファイバーの台が既約で、被約倉西空間に接触点を含む変形の方向と独立なもう一方向を得る。[定理 9.26](papers/sections/volume-fibres.tex) はこの場合の横断特異点を節点、尖点、二枝の二次接触、通常三重点に限る。一次ホモロジーの不変部分の次元を $c$ とすると被約で非正規交叉な値と滑らかな台の二重ファイバーは合わせて高々 $1-c$ 個。全て被約かつ $c=1$ なら六特異値の正規交叉型である。

**局所作用と剛性**　[分類稿 9.27–9.28](papers/sections/invariant-periods.tex) の局所トーラス作用から、[定理 9.29](papers/sections/irreducible-fibres.tex) は $M_1$ で一次ホモロジーの大域不変次元 $c=0$ なら、既約台の多重ファイバーを滑らかな二重・三重と節点型二重に限り、その格子を制限する。節点型二重の特異曲線は一本で枝は交換される。[補題 9.30](papers/sections/critical-algebra.tex) で $df$ の因子部分 $R$ を除くと、非被約な値 $\ell$ 個に対し残る臨界スキーム $Z$ 上で $h^0(Z,f^*T_C(-R)|_Z)=7-2\ell$（$c=0$）。[横断面の商](papers/sections/multiple-critical.tex) の計算は二成分の重複度が異なる場合も含む。

[定理 9.31](papers/sections/reduced-rigidity.tex) により $K_X$ が自明で $a(X)>0$ の $M_1$ では、ファイバーの被約性を仮定せず局所剛性と大域場の消滅が同値となり、剛なら倉西局所環は双対数環になる。非剛なら体積形式と射を保つ二次元の滑らかな部分芽がある。[自己同型群](papers/sections/vertical-automorphisms.tex) の有限性も局所剛性と同値である。剛なら底を固定する群の位数は高々二。滑らかな台の二重ファイバーがあれば必ず位数二で、これがなくて位数二なら重複度二の二成分が横断的に交わる特別な可約ファイバーが必要である。可約な値がある場合のこの二候補を[二重・三重稿](papers/double-fibres.tex)と[可約二重稿](papers/star-doubles.tex)で実現し、同型類まで決めた。全ての台が既約な場合の大域実現と変形同値類の全分類は未解決。七特異値で非剛なら [命題 10.20](papers/sections/seven-periods.tex) によって接次元が跳び得る周期変数は高々一つ。この型の実現は未解決。

**代数次元零**　[命題 9.32](papers/sections/zero-dimension-fields.tex) で、標準束自明な $M_1$ に独立な大域場が二つあればその Lie 環はアフィン変換の Lie 環で $h^{0,1}\ge1$ と示した。Picard 群零なら $h^0(T_X)=h^{1,0}\le1$。存在と全分類は未解決。

[分類稿 9.33–9.59](papers/sections/zero-dimension-fields.tex)（分類稿 v1.7）は $H^0(T_X)=H^1(\mathcal O_X)=0$ を仮定する。問題 C の解であることと、接束の Atiyah 類が階数十八の拡大束でただ一つの持ち上げをもつことが同値になる。有限ジェット群の表現から得られる一次・二次類の像を決定し、形式倉西環を Jacobian 環として記述した。非被約な周期を与えるポテンシャルの Hessian の余核で、規格化した Chern–Simons 積分の微分が相対 Atiyah 類の二乗の跡を表す。体積枠束の三次の濾過にこれらを同時に記述し、標準束自明な積の双正則自己同型の写像類への像の位数を高々168とした。

定理9.47・9.50は非零の正の $\partial\bar\partial$ 閉 $(1,1)$ カレントを使う。実解析的な形式なら一次変形が存在する。ある計量で密度の跡がノルムの $\sqrt 2$ 倍以上なら、接束の第二 Chern 類の Bott–Chern 表示との対が狭義正となる。補題9.48と定理9.50を独立に再検証し、前者では各葉が完備平坦であることまで示した。

**Balanced 計量と曲率**　定理9.55は、接束の平均曲率零の接続について曲率二乗の跡の一階・二階変分と対をとって零となる実 $(1,1)$ 形式を、自明なものを除き $H^1(T_X)$ の実化と同定する。定理9.54により、二乗が $i\partial\bar\partial$ 完全な一般の balanced 計量では、一階だけの消滅条件を課すと実次元がちょうど一つ増える。系9.56は二計量での一階変分の和の像の閉包の実余次元を $2h^1(T_X)$ と求める。定理9.57は体積で規格化した最小値の鞍点性、命題9.58は傾き零の異常流の長時間存在に必要な歪みの条件を与える。一次変形の非消滅は未証明で、問題 C は未決。[課題4の着手先](research/tasks/zero-dimension.md)を参照。

**第二 Betti 数零の三次元多様体**　分類稿定理 9.1・系 9.5 は連結コンパクト複素三次元多様体から滑らかな曲線への連結ファイバーの正則全射を扱う。$b_2(X)=0$ なら底は射影直線で幾何種数は高々一。非零正則三形式があれば $b_1(X)=0$、正則値のファイバーは二次元トーラス、射は代数的簡約で、一次のモノドロミーは非半単純。$R^1 f_*\mathcal O_X=\mathcal O\oplus\mathcal O(-2)$、$R^2 f_*\mathcal O_X=\mathcal O(-2)$、全成分数の超過は高々一。非自明な局所モノドロミーは少なくとも三か所。命題 9.7 により可約ファイバーがあれば一般トーラスは虚数乗法をもつ固定楕円曲線を商にもつ。さらに $M_1$ のように $b_3=2$ なら、系 9.6 が各ファイバーの Betti 数を局所モノドロミーと成分数から決め、二次の局所不変サイクルへの写像は高々一点を除き同型である。構成稿の例がこの場合を実現する。

**可約ファイバーと極大楕円 K3 曲面**　上の可約な場合、分類稿定理 9.8・9.10 は一次局所系の不変平面による商から切断つき極大楕円 K3 曲面を構成する。局所余不変群の捩れの位数の積を $d$ とすると、固定楕円曲線商の虚数乗法体は $\mathbf Q(\sqrt{-d})$ で、[35候補](scripts/elliptic_cm.py)に限られる。分類稿命題 9.12・定理 10.12・系 10.13 では $H^4(X,\mathbf Z)=0$ なら商は高々1,322同型類、さらに $H^2(X,\mathbf Z)=0$ なら909、小平次元も零なら608、標準束自明で K3 の特異ファイバーが全て乗法型なら403に[絞れる](scripts/cm_orders.py)。最後の場合を[半安定稿](papers/semistable.tex)で386同型類と確定した。この場合は可約な値で整数分裂する。特に $I_{19}+5I_1$ の幅19の値に可約ファイバーがあるときは指数19に限られる。幅1の値が可約なら指数1であり、[構成稿 命題9.13](papers/sections/real-cusp.tex) でその実現を示した。既約な台での被約性と局所整数分裂を加えると $H^4=0$ の下で五つの $j$ 値に限られる。商の同型類についてのこれらの上界は必要条件である。

**商の延長と多重種数**　同じ可約な場合に、定理 9.13 は既約台の重複度で底を被覆し、固定楕円曲線への商写像を局所的に延長する。命題 9.14 は整数コホモロジーの消滅の下で局所余不変群の捩れと商の格子の指数を結ぶ。定理 9.15・系 9.16 では K3 と三次元の体積の押し出しを比較し、小平次元零と $P_{12}=1$ の同値、既約台での重複度の制限を得る。標準束が自明なら $I_n$ 型の上で被約かつ対数標準となる。定理 9.18・系 9.19 は固定トーラスへの延長の最小次数を決定し、唯一の可約な値では全ての有限基底変換後にも延長を排除する。定理 9.20・系 9.21 は可約性の仮定なしに $P_{12}$ の判定と既約台での消滅次数公式を与える。

**検証の状態。** 定理 9.22 の正則性の証明案は曲線・曲面の両場合を独立に点検した。9.23–9.26 も独立に点検した。9.23 の整数 Leray の商と部分群を区別し、9.24 の降下と 9.26 の極の評価を補った。9.27–9.59・10.20 は証明を記した研究草稿。9.32–9.52 の主要な論証は個別に点検した。補題9.48と定理9.50は独立に再検証し、9.54–9.55の高周波による変分と同定にも別の独立点検を行った。9.30 の局所系・指標・次数、9.31 の因子上のコホモロジーと二段の連結写像、自己同型の局所対数と整数余不変群、等方群の指標と重複度の制約を個別に点検した。[検証点と先行研究](research/NOTES.md)を参照。外部査読・形式検証・新規性の確定は未了。

## 組版と再現

リポジトリ直下で TeX Live または MacTeX の LuaLaTeX、LuaTeX-ja、原ノ味フォント、BibTeX、latexmk を用いる。別のリポジトリのチェックアウトは不要。

```sh
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/s3xs3.tex"
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/classification.tex"
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/brauer-index.tex"
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/cusp-periods.tex"
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/elliptic-quotients.tex"
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/double-fibres.tex"
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/star-doubles.tex"
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/folded-cycles.tex"
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/mixed-fibres.tex"
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/additive-fibres.tex"
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/semistable.tex"
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/effective-semigroups.tex"
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/section-rings.tex"
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/cohomology-jumps.tex"
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/involution-quotients.tex"
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/deforming-pencils.tex"
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/resolved-deformations.tex"
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/translation-ranks.tex"
```

PDF と SyncTeX は `build/` に出力する。VS Code はこのフォルダを単独で開き、LaTeX Workshop の既定レシピを使う。複数の課題を同時に動かすときは課題ごとに作業コピーを分ける。原稿の参照と引用が解決し、ログに欠字や組版エラーがないことを確認する。

計算は Python 3.12 と SymPy 1.14 で検算した。`assert` を有効にする。局所計算の一致、原稿の数学的な検証、[存在一例の Lean 形式化](https://github.com/uedakazushi/s3xs3-lean) は区別する。

```sh
python3 scripts/elliptic_cm.py
python3 scripts/elliptic_fields.py
python3 scripts/affine_e8.py
python3 scripts/elliptic_dessins.py
python3 scripts/star_doubles.py
python3 scripts/folded_cycles.py
python3 scripts/mixed_fibres.py
python3 scripts/mixed_counts.py
python3 scripts/mixed_counts.py --count 3 8 8 11 0 1 -1 -1
python3 scripts/additive_kernels.py
python3 scripts/exceptional_fibres.py
python3 scripts/star_pairs.py
python3 scripts/star_primitives.py
python3 scripts/primitive_counts.py
python3 scripts/section_rings.py
python3 scripts/section_rings.py --count 1 1 1 1 0 1 1 2 0 1
python3 scripts/section_rings.py --split 1 0 1 1 2 0 1
python3 scripts/semistable.py
python3 scripts/cusp_graphs.py
python3 scripts/semistable_symbols.py
python3 scripts/semistable_torsion.py
python3 scripts/semigroups.py
python3 scripts/semigroups.py --count 1 0 1 1 1
python3 scripts/cm_orders.py
python3 scripts/contact_sphere.py
python3 scripts/angle_change.py
python3 scripts/real_period.py
python3 scripts/cusp_periods.py
python3 scripts/split_poles.py
python3 scripts/reeb_period.py
python3 scripts/zero_dimension.py
```

| 再現コード | 検算の範囲 |
| --- | --- |
| [zero_dimension.py](scripts/zero_dimension.py) | 分類稿 9.48・9.50・9.57 の行列式、曲率の双対錐、葉方向の混合二階微分、体積の Hessian を記号計算で検査。Python 3 と SymPy |
| [cm_orders.py](scripts/cm_orders.py) | 分類稿命題 9.12・系 9.17・10.13。島田・張の表2の格子データ、局所条件、判別形式の埋込みと被約二元形式の計算。Python 3.8 以上の標準ライブラリのみ |
| [reeb_period.py](scripts/reeb_period.py) | 分類稿 §15 の周期恒等式、Hessian の行列式、Fourier 係数の倍率、反転係数の第7次までと法 1–128 の原始剰余類数、15.15 の局所因子と形式的な鏡像対の順序付き計数。Python 3 と SymPy |
| [angle_change.py](scripts/angle_change.py) | 構成稿 §§9, 13 の局所反転、メリディアンの向き、直線束の周期、四つの錐の単模性と射影行列式。Python 3 と SymPy |
| [split_poles.py](scripts/split_poles.py) | 平行移動稿 補題4.1。幅19の極を分ける変形の小行列式と中心を移した係数、定理1.2 の階数の式の検算。Python 3.8 以上の標準ライブラリのみ |
| [cusp_periods.py](scripts/cusp_periods.py) | 相対周期稿の境界係数・Taylor 級数の余項・六つの60桁区間と有界な整数関係の排除。Python 3.8 以上の標準ライブラリのみ |
| [real_period.py](scripts/real_period.py) | 構成稿補題 9.8 の多項式、根の範囲、対数不等式と命題9.13の交点数・双対格子を有理数で検算。Python 3.8 以上と SymPy |
| [semigroups.py](scripts/semigroups.py) | 有効半群稿 §§2,6。保存した[区間](scripts/data/semistable_angles.tsv)を用いる整数検算。--table で形式、法、上限と該当剰余対数、例外と減少前後の個数。--count a b c A B で原始被約形式と互いに素な方向を指定。Python 3.8 以降。 |
| [modular_angles.py](scripts/modular_angles.py) | 同稿 §§3–5。区間の再計算は Python 3.12、python-flint 0.9.0 を用い python3 scripts/modular_angles.py --check。長時間を要する。--part i n でグラフ番号が法 n で i のものに分割できる。 |
| [semistable.py](scripts/semistable.py) | 半安定稿 §7。判別形式から局所条件を満たす格子と固定商を列挙。--forms で全386形式を出力。Python 3.8 以上の標準ライブラリのみ |
| [cusp_graphs.py](scripts/cusp_graphs.py)・[semistable_symbols.py](scripts/semistable_symbols.py) | 半安定稿 §7。三価グラフ191個から周回行列と相対カップ積を計算し、格子の列挙と照合 |
| [semistable_torsion.py](scripts/semistable_torsion.py) | 半安定稿 定理4.1・系7.1。外積の余不変群を使う2,700表示の位数と最大公約数の比較 |
| [involution_quotients.py](scripts/involution_quotients.py) | 対合商稿 §§2–3・7–8。底の二つの固定値と法二の式、商の二成分を交換する四等分点の周回式。Python 3.8 以上の標準ライブラリのみ |
| [cohomology_jumps.py](scripts/cohomology_jumps.py) | 一次コホモロジー稿 §§5–6。既存の二つの区間表で標識を分離し、位数二の場合と加法型の候補を照合する。貼り合わせの長さと追加の次数での次元の小例も検算する。Python 3.8 以上の標準ライブラリのみ |
| [section_rings.py](scripts/section_rings.py) | 全切断環稿 §§4–5。--table で全入力、--count で一つの環、--split で内部の既約元のない半群からの分割。既存の二つの相対周期表を使う。Python 3.8 以上の標準ライブラリのみ |
| [star_pairs.py](scripts/star_pairs.py)・[star_primitives.py](scripts/star_primitives.py)・[primitive_counts.py](scripts/primitive_counts.py) | 巡回被覆稿 §§14–17。星つきの極の二軌道と中心拡大、$J$ と基底、固定商の合併と最大値、半安定な対合の三標識を検算。Python 3.8 以上の標準ライブラリと下記の半安定型の区間表を使用 |
| [exceptional_fibres.py](scripts/exceptional_fibres.py) | 巡回被覆稿 §§9–13。根の指標、残す二軌道、整数第二ホモロジーの障害と半群の個数を検算。Python 3.8 以上の標準ライブラリのみ |
| [additive_kernels.py](scripts/additive_kernels.py)・[additive_diagrams.py](scripts/additive_diagrams.py) | 巡回被覆稿 §§5,8。残る鎖、局所指標、長さ二の分岐を許す被覆と超越格子を検算。Python 3.8 以上の標準ライブラリのみ |
| [mixed_counts.py](scripts/mixed_counts.py)・[mixed_angles.py](scripts/mixed_angles.py) | 節点・多重稿 §9。[区間](scripts/data/mixed_angles.tsv) を使う整数検算は Python 3.8 以上。--table と --count d a b c A B C D を使用可。区間の再計算は Python 3.12 と python-flint 0.9.0 で python3 scripts/mixed_angles.py --check。--part i n に対応 |
| [mixed_fibres.py](scripts/mixed_fibres.py) | 節点・多重稿 §8。特異値つきの核、判別式、外積と合同式を検算。Python 3.8 以上の標準ライブラリのみ |
| [period_lattices.py](scripts/period_lattices.py)・[folded_cycles.py](scripts/folded_cycles.py) | 正規交叉模型稿 §8。指定した局所像の逆像の整数基底と捩れ、三角形の判定と個数。Python 3.8 以上の標準ライブラリのみ |
| [elliptic_dessins.py](scripts/elliptic_dessins.py)・[star_doubles.py](scripts/star_doubles.py) | 可約二重稿 §8。三点分岐被覆と自由群の関係、局所格子、外積の位数、固定点と半群の個数。Python 3.8 以上の標準ライブラリのみ |
| [affine_e8.py](scripts/affine_e8.py) | 二重・三重稿 §§4,6,10。拡大 $E_8$ の部分図、巡回群での指標、メリディアンと基底、重複度の交換。Python 3.8 以上の標準ライブラリのみ |
| [elliptic_fields.py](scripts/elliptic_fields.py) | 固定商稿 §6 の35例を島田・張の表2と小平型からの上界に照合。Python 3.8 以上の標準ライブラリのみ |
| [elliptic_cm.py](scripts/elliptic_cm.py) | 分類稿定理 9.10・系 9.11 の小平型の整数列挙。Python 3.8 以上の標準ライブラリのみ |
| [contact_sphere.py](scripts/contact_sphere.py) | 分類稿 §11 の整数格子、平行移動、外積の不変部分を検査する。Python 3 と SymPy |

実 Reeb 流の補助ノートを含む組版は [研究ノート](research/NOTES.md) を参照。
