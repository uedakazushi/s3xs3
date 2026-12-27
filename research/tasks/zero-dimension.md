# 課題4　代数次元零と一次変形

2026-12-28 / v1.0　[研究方針](../../research/PLAN.md)・[研究ノート](../../research/NOTES.md)・[作業指示](../../AGENTS.md)・[文献](../../papers/references.bib)

## 開始指示

$X$ を $S^3\times S^3$ 上の $K_X\simeq\mathcal O_X$、$a(X)=0$ の複素構造とする。[分類稿の命題9.32](../../papers/sections/zero-dimension-fields.tex) の証明から、$H^0(T_X)=0$ なら $H^1(T_X)\ne0$ が従うかを調べる。まず $\operatorname{Pic}(X)=0$ が残る理由を明示し、特定の退化や曲線を仮定しない。これは [Reid の構想・問題 C](https://github.com/uedakazushi/reids-fantasy/blob/main/papers/reids-fantasy.tex) を内在的に解く方向である。

## 最初の帰着

$u=h^0(T_X)$ とおく。正則体積形式による同定と命題9.32の Frölicher スペクトル系列の計算から

$$
h^{1,0}\le u,\qquad h^1(T_X)=h^{1,1}+u-h^{1,0},\qquad h^1(T_X)\ge h^{0,1}.
$$

従って $u=0$ なら $h^{1,0}=0$、$h^1(T_X)=h^{1,1}$ となる。$h^{0,1}>0$ の場合には既に非消滅が従う。$H^1(X,\mathbb Z)=H^2(X,\mathbb Z)=0$ なので指数完全列により $\operatorname{Pic}(X)\simeq H^1(X,\mathcal O_X)$。残る場合は次の三条件が同時に起こり得るかである。

$$
u=0,\qquad \operatorname{Pic}(X)=0,\qquad h^{1,1}=0 .
$$

これは原稿の等式からの帰着で、矛盾は得られていない。特に $b_2=0$ だけで $h^{1,1}=0$ としない。問題 C の判定は標準束が正則に自明な標準の積上に限って参照する。

## 検証と達成基準

1. 系9.25から命題9.32への次元計算を、$h^{0,1}=1$ の仮定を外した状態で再点検する。次数ごとの微分の始域と終域を書き、上の三条件と両立する部分を確定する。
2. $h^{1,1}>0$ を強制する具体的な類を探す。存在を仮定した曲線や因子を使った議論は条件付き結果として切り分ける。失敗時は不足した仮定とそれを使う箇所を残す。
3. 三条件の同時成立の排除、または実現する複素構造の構成が最終目標である。条件付きの非存在や形式的に可能な次元表だけで問題 C の解決とはしない。[課題5の一節点境界](https://github.com/uedakazushi/reids-fantasy/blob/main/research/tasks/conifold.md) の構成が得られた場合もこの判定と突き合わせる。

## 編集と再現

このファイルと [代数次元零の入力](../../papers/sections/zero-dimension-fields.tex) を担当する。課題3の正の代数次元の入力は前提を照合して参照する。共有する分類稿本体に統合する場合は最新の main を取り込み、各項目の論理的な状態を維持する。

```sh
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/classification.tex"
```

## 大域場がある場合の研究ノート

- [9.32](../../papers/sections/zero-dimension-fields.tex) では $a=0$、$u=2$ と $h^{0,1}=0$ の両立を排除する。二つの場の括弧で決まる方向が消える楕円軌道で、正の実部をもつ時間周期を使う。横断の収縮固有方向に形式曲線を作るには共鳴のない側だけで十分。$u=1$ かつ Picard 群零なら一形式が一つあり、その微分が場を決める。場への評価が非零の接触型と、零の可積分型で存在を別に問う。
