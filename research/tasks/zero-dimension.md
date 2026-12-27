# 課題4　代数次元零と一次変形

2026-12-28 / v1.3　[研究方針](../PLAN.md)・[共通ノート](../NOTES.md)・[作業指示](../../AGENTS.md)・[分類稿の専用入力](../../papers/sections/zero-dimension-fields.tex)・[文献](../../papers/references.bib)

## 目標と判定

最優先目標は [問題 C](https://github.com/uedakazushi/reids-fantasy/blob/main/papers/reids-fantasy.tex) の否定的解決である。標準の積 $M_1=S^3\times S^3$ 上で正則体積形式と $\partial\bar\partial$ 補題を両立させる複素構造の有無を問う。以下では曲線や退化を仮定しない。正の代数次元での局所剛性と非被約な一次変形の消滅を区別する。

$u=h^0(T_X)$、$q=h^1(\mathcal O_X)$ とおく。問題 C の解なら $b_1=b_2=0$ と Hodge 分解から $u=q=0$。逆にこの二消滅を仮定すると指数列から $\operatorname{Pic}(X)=0$、従って $K_X\simeq\mathcal O_X$、有効因子がなく $a(X)=0$。この範囲で次は同値である。

- $\partial\bar\partial$ 補題が成り立つ。
- $t=h^1(T_X)=h^{1,1}=0$。
- 階数十八の拡大束 $\mathcal E$ の一次コホモロジーで $A=\operatorname{At}(T_X)$ がただ一つの持ち上げをもつ。
- 完備倉西環が $\mathbf C$ である。

分類稿の補題9.33、系9.36、定理9.39を参照。**この同時成立はまだ排除も実現もしていない。** $q>0$ なら命題9.32の次元計算から $h^1(T_X)\ge q$。$u=0$ の場合の残りは上の範囲に尽きる。

## 次に解く問題

1. **持ち上げの一意性を壊す。** $A$ は跡零対称テンソル束 $\mathcal U$ の非零一次類である。系9.36の連結写像 $\delta:H^1(\mathcal U)\to H^2(T_X)$ の $\delta A=\tau=\operatorname{tr}(A^2)$ が非零なら目的を達する。消える場合には Čech 代表 $A_{ij}$ を固定して $\delta_{\mathrm{Cech}} v=-b(A_{ij},A_{jk})$ を解き、得られる $\eta\in H^1(\mathcal E)$ の別の持ち上げを探す。右辺の符号は局所枠の選択に合わせる。二つの解の差が境界でないことが必要である。単なる有限ジェットの拡大の追跡と $\mathcal E\to T_X$ の線形微分作用素は、定理9.35と系9.36により使えない。
2. **三次の周期による規格化を使う。** 定理9.41–9.42の $\Phi$ に対し、$d_{\widehat R}\Phi$ は相対二次類に対応する。中心で $\tau=0$ でも、持ち上げの勾配を $\operatorname{Hess}(W)$ の像で割ると高次で障害が残り得る。最初の検査は $B=\widehat R/\mathfrak m^2$。$\Phi$ の二次形式を $W_3$ の一変数への代入で得る二次形式で割る。これは計算すべき障害の記述である。$t=0$ の場合には入力となる接方向自身がないから、変形の存在を仮定した計算だけでは非存在を示せない。
3. **接方向の存在を前提にしない検出法。** $T_X$ の Chern 曲率を $F$ とし、$dC=\operatorname{tr}(F^2)$、$\int C\wedge\Omega=\int C\wedge\bar\Omega=0$ とする。$\tau=0$ なら $C$ から完全形式を引いて $(0,3),(1,2)$ 部分を順に消去できる（下記）。仮想解では残る $(2,1)$ 部分の選択を $\partial\bar\partial$ 補題でさらに制限できる。この原始形式と安定接束の Hermitian–Yang–Mills 曲率を同時に扱い、非平坦性を検出する積分が残るかを調べる。$b_3>2$ の例にも適用できてしまう非消滅論は下記の比較で検査する。
4. [課題5](https://github.com/uedakazushi/reids-fantasy/blob/main/research/tasks/conifold.md) から原始一節点の候補が得られた場合、小解消上で $h^1(T_X)$ と局所自明な変形の次元を照合する。例外曲線をもつ対象での結果の適用範囲を明示する。

## 具体的な障害と検査

**三形式の原始形式。** $C$ の $(0,3)$ 部分は $\int C\wedge\Omega=0$ により $\bar\partial$ 完全である。完全形式を引いてこれを零にすると $C^{1,2}$ は $\bar\partial$ 閉で、$d_1^{1,2}[C^{1,2}]=[\operatorname{tr}(F^2)]$。従って補題9.33から $\tau=0$ と $C^{1,2}$ の消去可能性は同値である。さらにこのとき $dC$ は $\partial\bar\partial$ 完全である。実際、Chern 曲率の二乗の跡は実形式で、$\bar\partial$ 完全かつ $\partial$ 完全。$\bar\partial\gamma=dC$ なる $(2,1)$ 形式をとると $\partial\gamma$ は $\bar\partial$ 閉で $h^{3,1}=0$。$\partial\gamma=\bar\partial\rho$ とおく。$\rho$ は $(3,0)$ 型で、$\Omega$ の定数倍を引いて $\partial$ 完全にできるので、$\gamma$ を $\bar\partial$ 完全な補正で $\partial$ 閉にできる。$\gamma$ の $\partial$ コホモロジー類は $\bar\partial\gamma=dC$ が $\partial$ 完全なので、$d_1^{1,2}$ の共役 $H_{\partial}^{2,1}\to H_{\partial}^{2,2}$ の核にある。これは単射だから $\gamma$ は $\partial$ 完全になる。逆は明らかである。Gauduchon 条件は計量形式 $\omega$ の二乗に対する条件で、$\int\partial\bar\partial\beta\wedge\omega=0$ は保証しない。

**有限ジェットの限界。** 命題9.34の完全忠実性は一次拡大の全射性を含まない。実際、$\mathcal E$ はその失敗を常に与える。定理9.35で対象とするのは代数表現の Yoneda 拡大に由来する類であり、任意の解析的コホモロジー類を分類したわけではない。$A^{\smile3}=0$ は $b_3=2$ と $b_1=b_2=0$ に固有の Euler 数の消滅を使う。$A^{\smile2}$ 全体の消滅は未証明。

**他の位相型との対照。** $M_N=\#_N(S^3\times S^3)$ で $u=q=0$ なら $h^1(T_X)=h^{1,1}+N-1$。$N>1$ の標準束自明な $\partial\bar\partial$ 例では $h^{1,1}=0$ で $\tau=0$ だが $h^1(T_X)=N-1$。この場合 $H^2(T_X)$ の次元は $h^{1,1}=0$ であり、$H^1(T_X)$ の双対とは同定できない。Clemens 型について [Li, Theorem 1.1](https://arxiv.org/pdf/2202.10353#page=2) と [Rossi, Theorem 3.2](https://arxiv.org/pdf/math/0412514#page=14) 参照。射影的な小解消から出発し例外曲線に非自明な関係をもつ平滑化側では $b_3$ が少なくとも二増える。

**非被約な周期。** $W$ が Jacobian 環で零とまでは形式的にいえない。有限次元の例として $S=\sum_{i=1}^4 x_i^3+ab+a x_1x_2+b x_3x_4$ から $a,b$ を停留条件で消去すると $W=\sum x_i^3-x_1x_2x_3x_4$。Euler の等式で $3[W]=[x_1x_2x_3x_4]\ne0$ である。実際、勾配の初項は $3x_i^2$ の正則列で、随伴次数環では四変数の積が残る。次数一に六変数の空間、次数二にその双対を置き、微分を原点での Hessian、括弧を三次微分で与えれば二段の微分次数付き Lie 環となる。この代数例の複素多様体による実現は主張しない。

## 大域場がある場合と再現

命題9.32で $a=0,\ u=2$ と $q=0$ の両立を排除する。楕円軌道の時間周期の実部を正にとり、横断の収縮固有方向に形式曲線を作る。$u=1,\ q=0$ なら一形式が一つあり、その微分が場を決める。場への評価が非零の接触型と零の可積分型で存在を別に問う。

[分類稿](../../papers/classification.tex) の §9 末尾と序論、[専用入力](../../papers/sections/zero-dimension-fields.tex) が証明の所在である。ジェット群の表現計算、形式変形の符号と非被約周期、曲率の型と Artin 係数での双対性を論理点検した。外部査読、形式証明、個別の新規性の確定は未了。実在例の数値的な検算に依存しない。組版はリポジトリ直下で次を実行する。

```sh
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/classification.tex"
```
