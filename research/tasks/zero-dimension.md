# 課題4　代数次元零と一次変形

2026-12-28 / v1.6　[研究方針](../PLAN.md)・[共通ノート](../NOTES.md)・[作業指示](../../AGENTS.md)・[分類稿の専用入力](../../papers/sections/zero-dimension-fields.tex)・[文献](../../papers/references.bib)

## 目標と判定

最優先目標は [問題 C](https://github.com/uedakazushi/reids-fantasy/blob/main/papers/reids-fantasy.tex) の否定的解決である。標準の積 $M_1=S^3\times S^3$ 上で正則体積形式と $\partial\bar\partial$ 補題を両立させる複素構造の有無を問う。以下では曲線や退化を仮定しない。正の代数次元での局所剛性と非被約な一次変形の消滅を区別する。

$u=h^0(T_X)$、$q=h^1(\mathcal O_X)$ とおく。問題 C の解なら $b_1=b_2=0$ と Hodge 分解から $u=q=0$。逆にこの二消滅を仮定すると指数列から $\operatorname{Pic}(X)=0$、従って $K_X\simeq\mathcal O_X$、有効因子がなく $a(X)=0$。この範囲で次は同値である。

- $\partial\bar\partial$ 補題が成り立つ。
- $t=h^1(T_X)=h^{1,1}=0$。
- 階数十八の拡大束 $\mathcal E$ の一次コホモロジーで $A=\operatorname{At}(T_X)$ がただ一つの持ち上げをもつ。
- 完備倉西環が $\mathbf C$ である。

分類稿の補題9.33、系9.36、定理9.39を参照。**この同時成立はまだ排除も実現もしていない。** $q>0$ なら命題9.32の次元計算から $h^1(T_X)\ge q$。$u=0$ の場合の残りは上の範囲に尽きる。

## 曲率による非消滅と残る範囲

[定理9.50](../../papers/sections/zero-dimension-fields.tex) は、ある Hermitian 計量 $\gamma$ に関して非零の正の $\partial\bar\partial$ 閉 $(1,1)$ カレント $\chi$ の跡測度に対する密度 $A$ がほとんど至る所で

$$
\operatorname{tr}_\gamma A\ge\sqrt2\,|A|_\gamma
$$

を満たせば、接束の $\operatorname{tr}(F\wedge F)$ と $\chi$ の対が狭義正になることを示す。従って $\tau=\operatorname{tr}(\operatorname{At}(T_X)^2)\ne0$ である。位相的には $H^4(X,\mathbf R)=0$ なので、ここで測っているのは Bott–Chern 類である。行列式の計量を固定すると $8\pi^2c_2$ の曲率表示になる。

- **等号の排除。** 平均曲率零の接続で曲率の成分ごとに双対錐の境界点を得る。積分が零なら、台が全体であること（補題9.51）と狭義凸性で、曲率の零集合の外ではカレントの方向が一意となる。単射な主記号により密度の滑らかさが回復する。正定値部分は計量の局所変更で除ける。階数二では曲率が核に沿って消える。葉方向の二つの微分不等式から正則な直線分布を得て、強一意接続性と補題9.49で有理型に延長する。安定接束にそのような直線はない。
- **別の十分条件。** 定理9.47は滑らかな $\chi$ について $[\partial\chi]$ を調べる。実解析的なら固有値の条件は不要である。この場合だけから $\tau\ne0$ までは主張していない。$[\partial\chi]=0$ なら一意な完全実二形式 $B$ の $(1,1)$ 部分が $\chi$ である。補題9.48は $B^2\ne0$ の開集合の葉が複素平面で一意化されることを与え、補題9.49は $B^2$ に無限位数の零点が必要であることを与える。
- **検算。** 原始実形式の固有値 $x,y,-x-y$ に対し、$-f^2$ の行列は $Y=2\,\mathrm{diag}(y(x+y),x(x+y),-xy)$。$\operatorname{tr}Y=|Y|=2(x^2+xy+y^2)$ である。双対錐の内部は正定値性より弱い。例えば $Y=\mathrm{diag}(3,3,-1)$ は内部にある。系9.52の完全形式から直ちに balanced 計量を作ることはできない。

## 次に解く問題

1. **カレントの存在と退化を分ける。** $t=0$ で balanced 計量 $\omega$ が存在すれば、$\omega^2$ は $\partial\bar\partial$ 補題と $b_4=0$ により $i\partial\bar\partial$ 完全になる。このとき全ての非零の正の $\partial\bar\partial$ 閉 $(1,1)$ カレントが既に排除される。ここでは定理9.50の入力を作る方法は使えない。逆に balanced 計量がなければ、滑らかな実 $(2,2)$ 形式の正定値開錐と $i\partial\bar\partial$ の像の分離から、そのような非零のカレントを得る。仮想解なら定理9.50により、どの滑らかな計量を選んでも正測度の集合で固有値条件を破る。階数一や二つの固有値の比が非有界になる場所を調べる。特に階数一を許せば補題9.51の一様な評価も、密度を回復する楕円性も失われる。
2. **balanced の場合にも残る量。** $\tau=0$ なら $i\partial\bar\partial\beta_h=\operatorname{tr}(F_h^2)$ と書け、$t=0$ なら実原始形式 $\beta_h$ は $\partial+\bar\partial$ の像を除いて一意になる。$\omega^2=i\partial\bar\partial\zeta$ のとき $\int\beta_h\wedge\omega^2=\int\operatorname{tr}(F_h^2)\wedge\zeta$ を、行列式を固定した計量 $h$ について調べる。一階変分は $2i\int\operatorname{tr}(h^{-1}\dot h F_h)\wedge\omega^2$。平均曲率零では消える。$\zeta$ は一般に $\omega$ と一致せず、右辺の符号が核心である。$b_3>2$ でも通る主張は下記の既知例に照らす。
3. **持ち上げと変形。** $\tau=0$ のとき、異なる持ち上げの差が $H^1(T_X)$ で非零になる構成を探す。[閉二形式を添えたジェットの計算](lifted-jets.md) により、持ち上げを高階まで微分した後も有限次元代数表現の一次・二次拡大に限る方法では検出できない。定理9.42–9.44は体積枠束の通常の正則 de Rham 濾過に $W,\Phi,d\Phi$ を同時に記述する。特に厚みをもつ底で $\Phi$ の二次項を $W_3$ の方向微分による二次式で割ったものが次の検査対象である。ただし $t=0$ なら入力方向がない。
4. **コニフォールドとの接続。** 定理9.45–9.46で使う $s_D$ は実枠接続を固定した実三次類である。$\tau=0$ と $u=q=0$ が族上で保たれるとき、写像類モノドロミーの像は高々168。特に絶対三次への作用が自明な双正則写像の写像類は $\Theta_7$ に入る。[課題5](https://github.com/uedakazushi/reids-fantasy/blob/main/research/tasks/conifold.md) の一般のループにこの仮定を置けるとは限らない。階数一の非自明な Picard–Lefschetz 変換がある族では、既に周期直線の不変性から仮定が外れる。高い $b_3$ の多様体への適用もしていない。

## Balanced の場合の規格化された最小値

$\tau=0$ とし、実 $(1,1)$ 形式 $\zeta$ で $\Xi=i\partial\bar\partial\zeta$ が正定値になるものを考える。$t=0$ で balanced 計量がある場合は必ずこの状況になる。$\Xi=\omega^2$ の正の平方根は滑らかである。実際、局所枠では $\omega$ の行列の余因子行列が指定されるので、逆行列に行列式の平方根を掛ければよい。接束の計量 $h$ の行列式を固定して

$$
I_\Xi(h)=\int_X\zeta\wedge\operatorname{tr}(F_h\wedge F_h),
\qquad m(\Xi)=\inf_h I_\Xi(h)
$$

とおく。定理9.43–9.44の後の議論より曲率二乗の跡は $i\partial\bar\partial$ 完全で、$I_\Xi$ は $\zeta$ に依存しない。二計量の差には Donaldson 汎関数の二次特性形式と同じ計算を使う（[Phong–Sturm (6.32)–(6.34)](https://arxiv.org/pdf/0801.4179v2#page=30)）。ここでは最小値の加法定数も固定される。

$h_r=h_0\exp(rs)$、$s$ は $h_0$ 自己共役で跡零とする。定理9.50の前後の変分式と $d\Xi=0$ より

$$
I_\Xi'=2i\int_X\operatorname{tr}(sF_{h_r})\wedge\Xi,\qquad
I_\Xi''=2i\int_X\operatorname{tr}(\partial_{h_r}s\wedge\bar\partial s)\wedge\Xi .
$$

第二式は部分積分で得られ、非負である。等号なら $s$ は正則となり、命題9.34からスカラーであり零となる。従って $\omega$ に関する平均曲率零の計量 $h_\Xi$ が唯一の最小点である。特に次が従う。

- $m$ は一次斉次の凹関数で、$m(\Xi+\Xi')\ge m(\Xi)+m(\Xi')$。等号は二つの最小計量が同じことと同値である。実際、左辺の最小点を右辺の二項に代入すればよい。
- 各 $\Xi$ に対し、任意に近くに不等式が厳密になる $\Xi'$ がある。$F_{h_\Xi}\ne0$ の点でその曲率と積が零でない実 $(2,2)$ 値をとり、局所二次式とカットオフで $i\partial\bar\partial\eta$ として実現する。小さい非零の $\epsilon$ について $\Xi'=\Xi+\epsilon i\partial\bar\partial\eta$ は正定値で、$h_\Xi$ は $\Xi'$ に対する平均曲率零の方程式を満たさない。
- 正定値な $\zeta_0$ が $-i\partial\bar\partial\zeta_0=\Xi>0$ を満たすなら、$\zeta_0$ を底の計量として平均曲率零の接続を代入すれば $m(\Xi)<0$。一方、ある $h$ で $\operatorname{tr}(F_h^2)=i\partial\bar\partial\beta_h$ かつ $\beta_h>0$ というだけでは、一つの関数値が正であることしか分からない。$h=h_\Xi$ でこの正値性が得られれば矛盾する。

この評価は $b_3=2$ に固有の結論をまだ与えない。正負どちらのポテンシャルについても存在を仮定に入れないことが今後の課題である。

## 具体的な障害と検査

**三形式の原始形式。** $C$ の $(0,3)$ 部分は $\int C\wedge\Omega=0$ により $\bar\partial$ 完全である。完全形式を引いてこれを零にすると $C^{1,2}$ は $\bar\partial$ 閉で、$d_1^{1,2}[C^{1,2}]=[\operatorname{tr}(F^2)]$。従って補題9.33から $\tau=0$ と $C^{1,2}$ の消去可能性は同値である。さらにこのとき $dC$ は $\partial\bar\partial$ 完全である。実際、Chern 曲率の二乗の跡は実形式で、$\bar\partial$ 完全かつ $\partial$ 完全。$\bar\partial\gamma=dC$ なる $(2,1)$ 形式をとると $\partial\gamma$ は $\bar\partial$ 閉で $h^{3,1}=0$。$\partial\gamma=\bar\partial\rho$ とおく。$\rho$ は $(3,0)$ 型で、$\Omega$ の定数倍を引いて $\partial$ 完全にできるので、$\gamma$ を $\bar\partial$ 完全な補正で $\partial$ 閉にできる。$\gamma$ の $\partial$ コホモロジー類は $\bar\partial\gamma=dC$ が $\partial$ 完全なので、$d_1^{1,2}$ の共役 $H_{\partial}^{2,1}\to H_{\partial}^{2,2}$ の核にある。これは単射だから $\gamma$ は $\partial$ 完全になる。逆は明らかである。Gauduchon 条件は計量形式 $\omega$ の二乗に対する条件で、$\int\partial\bar\partial\beta\wedge\omega=0$ は保証しない。

**有限ジェットの限界。** 命題9.34の完全忠実性は一次拡大の全射性を含まない。実際、$\mathcal E$ はその失敗を常に与える。定理9.35で対象とするのは代数表現の Yoneda 拡大に由来する類であり、任意の解析的コホモロジー類を分類したわけではない。$A^{\smile3}=0$ は $b_3=2$ と $b_1=b_2=0$ に固有の Euler 数の消滅を使う。$A^{\smile2}$ 全体の消滅は未証明。

**他の位相型との対照。** $M_N=\#_N(S^3\times S^3)$ で $u=q=0$ なら $h^1(T_X)=h^{1,1}+N-1$。$N>1$ の標準束自明な $\partial\bar\partial$ 例では $h^{1,1}=0$ で $\tau=0$ だが $h^1(T_X)=N-1$。この場合 $H^2(T_X)$ の次元は $h^{1,1}=0$ であり、$H^1(T_X)$ の双対とは同定できない。Clemens 型について [Li, Theorem 1.1](https://arxiv.org/pdf/2202.10353#page=2) と [Rossi, Theorem 3.2](https://arxiv.org/pdf/math/0412514#page=14) 参照。射影的な小解消から出発し例外曲線に非自明な関係をもつ平滑化側では $b_3$ が少なくとも二増える。

**非被約な周期。** $W$ が Jacobian 環で零とまでは形式的にいえない。有限次元の例として $S=\sum_{i=1}^4 x_i^3+ab+a x_1x_2+b x_3x_4$ から $a,b$ を停留条件で消去すると $W=\sum x_i^3-x_1x_2x_3x_4$。Euler の等式で $3[W]=[x_1x_2x_3x_4]\ne0$ である。実際、勾配の初項は $3x_i^2$ の正則列で、随伴次数環では四変数の積が残る。次数一に六変数の空間、次数二にその双対を置き、微分を原点での Hessian、括弧を三次微分で与えれば二段の微分次数付き Lie 環となる。この代数例の複素多様体による実現は主張しない。

## 大域場がある場合と再現

命題9.32で $a=0,\ u=2$ と $q=0$ の両立を排除する。楕円軌道の時間周期の実部を正にとり、横断の収縮固有方向に形式曲線を作る。$u=1,\ q=0$ なら一形式が一つあり、その微分が場を決める。場への評価が非零の接触型と零の可積分型で存在を別に問う。

[分類稿](../../papers/classification.tex) の §9 末尾と序論、[専用入力](../../papers/sections/zero-dimension-fields.tex) が証明の所在である。ジェット群の表現計算、形式変形の符号と非被約周期、曲率の型と Artin 係数での双対性を論理点検した。体積枠束の濾過、写像類の上界、葉の完備性、有限位数での延長、曲率の等号条件と葉の積分も個別に点検した。外部査読、形式証明、個別の新規性の確定は未了。実在例の数値的な検算に依存しない。組版はリポジトリ直下で次を実行する。

```sh
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/classification.tex"
```
