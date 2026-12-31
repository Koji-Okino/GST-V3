# Generative Structural Theory v3.117 — Algebraicity and Finiteness for Five Binary Forms of Degree Nine

**確定版　和文証明**　2026年12月23日  
Koji Okino · SD Lab LLC · ORCID 0009-0003-9273-9813  
DOI 10.5281/zenodo.25492427

### 概要

零形式を含む相異なる五つの実二元九次形式の最大公約数を1とする。十個の三点ヴァンデルモンド積の最大公約数の次数が18を超えると仮定する。

> 規格化係数はすべて実代数的であり、実数上の規格化ラベル付き実現は高々 $71\,334$ 件である。

規格化係数体の超越次数が1なら、五つの二次因子が共通極をもつ。この場所の局所割当154件をすべて排除する。還元後の方程式だけでは除けない一点では、二次項と三次項により非零の先頭ベクトルが存在できないことを示す。

### 実現数の上界

代数性と半代数性から有限性が従う。さらに射影境界で二つの残存交差を求め、基準次数を $16\,152$ から $15\,852$ に下げて有限集合の大きさを評価する。実現の存在は未解決である。

### 証明の構成

第1、2節で局所割当に帰着する。第3～6節では互いに重ならない56件、76件、10件、12件の四群を扱う。第6節で有限性を証明し、第7、8節で上界を求める。

## 1　代数性と有限性

零形式を含む相異なる五つの実二元九次形式 $F_1,\ldots,F_5$ の最大公約数を1とし、次を仮定する。

$$
\mathcal V=\gcd_{i<j<k}\big((F_i-F_j)(F_i-F_k)(F_j-F_k)\big),\qquad\deg\mathcal V>18.\tag{1}
$$

このとき $\deg\mathcal V=19$ である。分割根では五つの値が二ブロックに分かれる。互いに素な分割因子を小さい側のブロックで表示する。次数は [1, 第1節] による。

$$
\begin{array}{c|cc|cccccccccc}X&A&B&F&G&H&I&J&K&L&M&N&O\\\hline \text{block}&1&2&12&13&14&15&23&24&25&34&35&45\\d_X&1&1&2&1&2&2&2&1&2&1&2&2\end{array}\tag{2}
$$

$G,K,M$ を $0,1,\infty$ に送り、有限因子をモニックにする。残る九因子 $\mathcal D=\{A,B,F,H,I,J,L,N,O\}$ の16係数が $\mathbb Q$ 上生成する体を $k$ とする。共通の平行移動と倍率を第2節のように固定し、[5, 第1節] の規格化ラベル付き実現集合 $\mathcal X$ を用いる。

### 定理1

$$
\boxed{\operatorname{trdeg}_{\mathbb Q} k=0\quad\text{for every realization},\qquad \#\mathcal X<\infty.}\tag{3}
$$

$k$ は [5] の規格化された形式の係数体に等しい。実際、モニックな分割因子はその体上の最大公約数として得られ [5, 第2節]、逆に (6) の第1、2、4、5行から四形式を復元できる。[5, 定理1] により超越次数は高々1である。第6節末まで1と仮定する。この場合は19根すべてが単根で、標点以外の16根が動く [2, 定理1]。$\overline{\mathbb Q}k$ を関数体とする $\overline{\mathbb Q}$ 上の滑らかな射影曲線で、$Y$ の係数が極をもつ場所の集合を $\mathcal P_Y$ とする。[1, 定理1] から次を得る。

$$
\varnothing\ne\mathcal P_N=\mathcal P_O\subseteq\mathcal P_F=\mathcal P_H=\mathcal P_J.\tag{4}
$$

$\mathcal P_N$ の一つの場所を固定する。以下の排除はすべてこの同じ場所について行う。

### 局所記法

固定した場所で $\nu=-\operatorname{ord}$、$\nu(0)=-\infty$ とする。アフィン変数 $t$ で書いた斉次因子 $Y$ と評価が非零となる標点 $C$ について次と置く。

$$
x_Y=\max_i\nu([t^i]Y),\qquad u_{CY}=x_Y-\nu(Y(C)),\qquad\Lambda=\nu(\lambda).\tag{5}
$$

最大位数の係数で割って還元すれば、積に対し $x$ は加法的である。この原始還元は非零定数倍を除き定まる。無限遠では元の斉次次数を用いる。極をもつモニック二次式の一次係数の位数が $x_Y$ なら無限遠の重複度は1、それより小さければ2となる。

上線は整な係数の還元を表す。$u/v$ が1に還元されることを $u\sim v$、位数が $c$ 以下の量を $O_\nu(c)$ と書く。第4節の高次項の議論では通常の零点位数を使う。

## 2　十一射影

第5形式を差し引いて省き、$\mathbf F=(x,y,z,w)^{\mathsf T}$ を無限遠で $(0,0,1,1)^{\mathsf T}$ に規格化する。因子 $Y$ の根での値は5を含まないブロックの指示ベクトル $e_Y$ に比例する。左列は中央の因子の積に右列を掛けたものに等しい [1, (6)]。アフィン式では $G=t$、$K=t-1$、$M=1$ とする。

$$
\begin{array}{c|l|c}r_j\mathbf F&\Pi_j&\text{factor}\\\hline w&ABFGJO&1\\ z&ABFHKN&1\\ z-w&ABFILM&\lambda\\ z-y&AHIJO&1\\ w-x&BHJLN&1\\ z-y+w&AJKNO&Q\\ z-y-w&AJLMO&Z\\ w-x+z&BGHNO&P\\ w-x-z&BHIMN&S\\ x-y-w&FHLO&W\\ x-y+z&FIJN&V\end{array}\tag{6}
$$

$A=t-a$、$B=t-b$ とする。$F,H,I,J,L,N,O$ の一次係数を $f,h,i,j,\ell,n,o$ と書く。六つの余因子の斉次次数は1である。

$$
\begin{aligned}D&=n-o,\qquad \lambda=h-j-1+D,\\ Q&=2t+h+i+f-b+2-2n,\\ P&=2t+j+\ell+f-a-1-2o,\\ W&=-t+i+2b+1-2D,\qquad V=t-\ell-2D-2a,\\ {}[t]Z&=h+i-f+b,\qquad [t]S=j+\ell-f+a+1.\end{aligned}\tag{7}
$$

### 二端点の恒等式

[1, (7)～(10)] を用いる。多項式 $T$ は高々二次。鏡映で $Q,P$、$Z,S$、$W,V$ が符号を除き交換される。行番号の置換は $(1\,2)(4\,5)(6\,8)(7\,9)(10\,11)$ である。

$$
\begin{aligned}HKN-GJO&=\lambda IL,& HI+BFG&=KNQ,\\ JL+AFK&=GOP,&HI-BFG&=LZ,\\JL-AFK&=IS,&FT&=AIO-BLN,\\JT&=ABKN+LOW,&HT&=-ABGO+INV .\end{aligned}\tag{8}
$$

添字0、1を評価に用い、$r=H_0/Q_0$、$p=J_1/P_1$ と置く。次の関係を用いる。

$$
\begin{aligned}
2r(h-r)&=\lambda\ell,&2p(j+2-p)&=-\lambda(i+2),\\
rH_0&=\lambda L_0,&O_1&=pL_1,\\
N_0&=-rI_0,&aO_0&=brL_0,\\
J_0L_0&=-aF_0,&W_0L_0^2&=a^2I_0 .
\end{aligned}\tag{9}
$$

零で $JL-AFK=IS$ から次の第一式を得る。$FT$ を零で評価し (9) を使うと $F_0T_0=-2aI_0O_0$。これを $HT$ に代入して第二式を得る。

$$
S_0=-2aF_0/I_0,\qquad I_0F_0V_0=-2B_0L_0H_0.\tag{10}
$$

$\mathcal D$ の分割因子はすべて標点と互いに素。余因子では (6) の対応行に標点がないとき評価を追跡する。その行は標点の指示ベクトルを消さないので評価は非零である。追跡外の $GP,KQ,MZ,MS$ にも重複度の判定を課す。

### 共通極の抽出

[1, 第3～5節] を用いる。各射影行の位数は最終列を含めた因子の位数の和である。位数の小さい順に行を累積した集合から全体集合を除いた列が旗となる。空の旗では十一行の位数が一致する。割当は三標点における原始還元の重複度を含む。接触ベクトルと隣接する水準の段差は、所属極線とその段差を正の重みで合成したものとなる。実際、零座標を除いた後、正を要求する座標が相対内部を定めるので、全極線の和の十分小さい正倍を先に引くことができる。

[1] の cones.tsv の1,161行から $F,H,J,N,O$ の無限遠での重複度が正のものを選ぶと154件、相異なる極線145本を得る。鏡映は $t\mapsto1-t$ と $(12)(34)$ の合成で、$A,B$、$H,J$、$I,L$、$N,O$ を交換する。固定されるものが20件、対が67組。各類の最小データ行番号順に1から番号を付ける。common116.tsv と同じ順である。

$$
\begin{array}{c|l|r|r}\text{section}&\text{classes}&\text{assignments}&\text{orbits}\\\hline 3&20\text{--}33,\ 51\text{--}64&56&28\\4&1\text{--}19,\ 34\text{--}50,\ 65\text{--}73&76&45\\5&74\text{--}81&10&8\\6&82\text{--}87&12&6\\\hline &\text{total}&154&87\end{array}\tag{11}
$$

最初の二群は無限遠の台と第4節の空の旗の条件で区別する。最後の二群で旗の最大の集合は $\{1,2,3\}$ または鏡映を除き $\{2,6\}$。common116.py と index117.py で分類と以下に用いる極線データを検査する。

## 3　七因子からなる二つの台

無限遠の分割因子の台が $AFHJLNO$ または $BFHIJNO$ となる56件をすべて除く。鏡映で前者にそろえる。次表の極線番号は [1] の rays.tsv のデータ行を指す。件数はこの向きだけのものである。

$$
\begin{array}{c|r|ccc}
\text{rays}&\text{count}&x_F=x_H=x_N&x_J&x_O\\\hline
2,8&12&d&d&d\\
2,8,268&4&d&d&d\\
2,8,9&12&d+m&d+2m&d
\end{array}\tag{12}
$$

極線2、8の重みを $d,e>0$ とする。初めの二行では $m=0$ とし、最終行では極線9の重みを $m>0$ とする。[1, 第4節] により各行に挙げた全極線に正の重みを使える。非零成分を次に示す。右列の各記号は接触座標を表し、値を明記しない成分は1である。

$$
\begin{array}{c|l}
2& MF,MH,MJ,MN,MO\\
8& MA,ML,MP,MV\\
9& MA,MF,MH,MN,\quad MJ=MP=MW=2\\
268& GF,GI,GJ,GN,GZ,GW,\quad GB=GO=2
\end{array}\tag{13}
$$

どの行でも $F,H,N$ の原始還元は無限遠で単根をもつ。$m=0$ では $O$ も、$m>0$ では $J$ も同様である。(13) と [1, (11)～(12)] から次を得る。

$$
\begin{aligned}
x_A&=e+m,& x_L&=x_V=e,&x_P&=e+2m,\\
x_B&=x_I=x_Q=0,&x_W&=2m,&\nu(r)&=d+m,\\
x_Z&=d+m-e,& x_S&=d+e+2m,&\Lambda&=2d+2m-e.
\end{aligned}\tag{14}
$$

特に極線268の正の重みは (14) に影響しない。$\nu(N_0)-\nu(I_0)$ および $\nu(I_0)+u_{GZ}$ に対するこの極線の寄与は相殺する。いずれの場合にも [1, (7)～(10)] の係数恒等式を用いる。

### 五因子の極位数が等しい場合

$m=0$ とする。$W$ が整なので $n-o$ は整である。従って $2d-e=\nu(\lambda)\le d$ より $e\ge d$。$Q$ と $[t]Z$ は整であり、$\nu(n)=d>0$ だから、それらの式により $h/n,f/n,o/n$ はすべて1に還元される。

以下で指定するスカラーで割った後の還元をハットで示す。上線の内側では元の記号の意味を保つ。還元後の式でハットのない $F,H,I,J,L,N,O$ は対応する多項式の定数項を表す。$K=t-1$ とし、割らずに還元したものを $\widehat B=t-\beta$、$\beta=\bar b$ および $\widehat I=t^2+\iota t+I$ と書く。

$$
\begin{aligned}
\widehat Y&=\overline{Y/n}=t+Y\quad (Y=F,H,N,O),&
\widehat J&=\overline{J/n}=vt+J,\\
\widehat L&=\overline{L/a}=lt+L,&
\widehat W&=\bar W=-t+w,\\
P_*&=\overline{P/a},\quad c=\overline{S/(an)},&
\widehat Z&=\overline{aZ/n},\\
R&=\overline{r/n},\quad \Delta=\overline{\lambda a/n^2},&
\tau&=\overline{T/a}.
\end{aligned}\tag{15}
$$

(15) で $R,\Delta,H,L$ は非零である。これは (13)～(14) と $u_{GH}=u_{GL}=0$による。$P_*,c$ は定数であり、後者には $\nu([t]S)\le e<d+e$ を使う。$A/a,V/a$ はそれぞれ $-1,-l-2$ に還元される。$FT$ の式を $an$ で割り係数ノルムの乗法性を使えば $T/a$ は整となる。従って次を得る。

$$
\begin{aligned}
E&=\widehat H K\widehat N-t\widehat J\widehat O-\Delta\widehat I\widehat L=0,\\
U&=\widehat J\widehat L-K\widehat F-t\widehat O P_*=0,\\
\widehat H\widehat I-t\widehat B\widehat F&=\widehat L\widehat Z,\qquad
\widehat J\widehat L+K\widehat F=c\widehat I,\\
\widehat F\tau&=-\widehat I\widehat O-\widehat B\widehat L\widehat N,\\
\widehat J\tau&=-\widehat B K\widehat N+\widehat L\widehat O\widehat W,\\
\widehat H\tau&=t\widehat B\widehat O-(l+2)\widehat I\widehat N .
\end{aligned}\tag{16}
$$

$$
\begin{aligned}
2R(1-R)&=\Delta l,& RH&=\Delta L,&N&=-RI,\\
O&=\beta R L,& JL&=-F,& cI&=-2F,\\
-(l+2)IF&=2\beta LH.
\end{aligned}\tag{17}
$$

$E$ と $\widehat F\tau,\widehat J\tau$ の式で三次係数を比べる。

$$
1-v=\Delta l,\qquad [t^2]\tau=-1-l,\qquad (1-v)(1+l)=0.\tag{18}
$$

従って $l=0$ または $l=-1$ である。$l=0$ なら (17)～(18) から $R=v=1$、$H=\Delta L$。すると $[t^2]E=0$ より $-J+N-O-1=0$。$\widehat J\tau$ と $\widehat F\tau$ の二次係数の式を引き合わせると $F-\iota-\beta=0$ を得る。一方、$\widehat L\widehat Z$ は高々一次なので (16) の第三行から $F-\iota-\beta=H\ne0$ となる。

### 残る傾き

$l=-1$ として $y=RI/L$ と置く。$\widehat J\widehat L+K\widehat F=c\widehat I$ の上位二係数も使い (16)～(18) から次を得る。

$$
\begin{aligned}
\Delta&=2R(R-1),&v&=1+\Delta,&P_*&=-1-v,\\
c&=-\Delta,& H&=2L(R-1),& I&=yL/R,\\
F&=\Delta I/2,& J&=-F/L,& \beta&=-y^2/(4R),\\
\iota&=(F-J+Lv-1)/c,& N&=-RI,& O&=\beta RL .
\end{aligned}\tag{19}
$$

$[t^2]\tau=0$ なので $\widehat H\tau$ と $\widehat F\tau$ の二次係数を比べると $2N-2O-L=0$ となる。すなわち $Y=y^2-4y-2=0$ である。$I$ や $y$ による除算は使っていない。

(19) を代入し、$2[t^2]E/L$、$-2[t]E/L$、$-[t]U$ を順に $y$ について $Y$ で割った剰余をとる。次の三式はいずれも消えなければならない。

$$
\begin{aligned}
A_1&=4R^2y-6R^2-6Ry+10R+2y-5,\\
A_2&=L(-4R^2+2Ry+4R-2y-2)+3Ry+8R-5y-6,\\
A_3&=L(2R^2y-R^2-Ry+R+y)-Ry+y-1.
\end{aligned}\tag{20}
$$

$\operatorname{Res}_u$ で変数 $u$ についての終結式を表す。次の二式は同じ $R$ で消える必要があるが、$\mathbb Q[R]$ でのモニック最大公約数は1であり、この場合も除かれる。

$$
\gcd\bigl(\operatorname{Res}_y(A_1,Y),
\operatorname{Res}_y(\operatorname{Res}_L(A_2,A_3),Y)\bigr)=1.\tag{21}
$$

### 五因子の極位数が異なる場合

$m>0$ とする。$J$ の原始還元は無限遠で単根をもつので、$\lambda$ の最大極位数の項は $-j$ のみである。従って $2d+2m-e=d+2m$ より $e=d$。$W$ の最大極位数の項は $-2n$ のみなので $2m=d+m$、すなわち $d=e=m$ となる。

ここで $\nu(n)=2m$、$\nu(j)=3m$。$x_Q=0$、$x_Z=x_V=m$ と [1, (7)] から $f/n,h/n,a/n$ の剰余は $1,1,-1$ となる。$s=n^2/j$ と置くと $\nu(s)=m$ である。$K,\widehat B,\widehat I$ は先と同様に書き、ハットと剰余定数を次のように定め直す。

$$
\begin{aligned}
\widehat Y&=\overline{Y/n}=t+Y\quad(Y=F,H,N),&
\widehat J&=\overline{J/j}=t+J,\\
\widehat L&=\overline{L/s}=lt+L,&\widehat O&=\overline{O/s}=ot+O,\\
\widehat Q&=\bar Q=2t+q,& V_*&=\overline{V/s},\\
R&=\overline{r/n},\quad c=\overline{S/n^2},&
\tau&=\overline{T/s}.
\end{aligned}\tag{22}
$$

$x_S=4m$、$\nu([t]S)\le3m$ なので $S/n^2$ は非零定数に還元される。$R,L,V_*$ は非零で、$A/n,W/n,P/j,\lambda/j$ はそれぞれ $1,-2,1,-1$ に還元される。$FT$ の式より $T/s$ は整である。$\kappa=\overline{n^3/j^2}$ とすると次の還元を得る。

$$
\begin{aligned}
E&=\widehat H K\widehat N-t\widehat J\widehat O+\widehat I\widehat L=0,\\
U&=\widehat H\widehat I+t\widehat B\widehat F-K\widehat N\widehat Q=0,\\
\widehat J\widehat L+K\widehat F&=t\widehat O,\qquad
S_*=\widehat J\widehat L-K\widehat F-c\widehat I=0,\\
\widehat F\tau&=\widehat I\widehat O-\widehat B\widehat L\widehat N,\\
\widehat J\tau&=\widehat B K\widehat N-2\kappa\widehat L\widehat O,\\
\widehat H\tau&=-t\widehat B\widehat O+V_*\widehat I\widehat N.
\end{aligned}\tag{23}
$$

第三行より $o=l+1$、$c=l-1$。最後の二式の三次項より $[t^2]\tau=1$、$V_*=o+1=l+2$ である。$P/j$ の還元は1なので $p=J_1/P_1$ は $1+J$ に還元される。$2p(j+2-p)=-\lambda(i+2)$ を $j$ で割って $\iota=2J$ を得る。[1, (9)～(10)] の端点恒等式から次を得る。

$$
\begin{aligned}
2R(1-R)&=-l,& RH&=-L,&N&=-RI,\\
O&=-\beta R L,& JL&=F,&cI&=2F,\\
H&=Rq,& IF(l+2)&=2\beta LH.
\end{aligned}\tag{24}
$$

$y=J$ と置く。次の代入の分母はすべて非零である。

$$
\begin{aligned}
l&=2R(R-1),& o&=l+1,& c&=l-1,\\
H&=-L/R,& F&=yL,&I&=2yL/c,\\
\beta&=-Ry^2(l+2)/c,& \iota&=2y,& q&=H/R,\\
N&=-RI,& O&=-\beta RL .
\end{aligned}\tag{25}
$$

代入後の次の四式は $L$ について一次の多項式である。

$$
\begin{aligned}
f_1&=Rc[t^2]E,& f_2&=Rc[t]E/L,\\
f_3&=R^2c[t^2]U,& f_4&=[t]S_* .
\end{aligned}\tag{26}
$$

$j=1,3,4$ について $G_j=\operatorname{Res}_L(f_j,f_2)$ とする。モニック最大公約数は次の通りとなる。

$$
\begin{aligned}
&\gcd\bigl(\operatorname{Res}_y(G_1,G_4),\operatorname{Res}_y(G_3,G_4)\bigr)\\
&\qquad=R^{12}(R^2-R+1)^2(2R^2-2R-1)^2/4 .
\end{aligned}\tag{27}
$$

共通解があればこの最大公約数は消える。しかし $R\ne0$、$2(R^2-R+1)=V_*\ne0$、$2R^2-2R-1=c\ne0$ であり矛盾する。これで (12) の最終行も除かれ、鏡映を含む56件の排除が完了する。pole117.py で (12)～(13) を検査し、(20)～(21) と (26)～(27) を有理数体上で再現できる。

## 4　九因子が極をもち旗が空の場合

第1～19、34～50、65～73類の76件では、九つの分割因子すべてが極をもち、旗は空である。両有限標点で分割因子の接触はすべて零である。還元で75件を除き、最後の1件は局所環で三つの位数を比較して除く。

### 零での規格化

本節に限り元の因子を上付きの $\circ$ で、その零における値を下付きの 0 で表す。九つの分割因子および $Q,Z,S,W,V,T$ について $Y=Y^\circ/Y_0$ と置く。例外の規格化と定数を次で定める。

$$
P=\frac{O_0P^\circ}{J_0L_0},\qquad u=\frac{B_0F_0}{H_0I_0}.\tag{28}
$$

特に [1, (9)] から $J_0L_0=A_0F_0$ および $A_0I_0O_0=-B_0L_0N_0$ である。従って $J_0O_0/(H_0N_0)=-u$ および $F_0T_0=2A_0I_0O_0$ を得る。また $J_0T_0=-2A_0B_0N_0=2L_0O_0W_0$ かつ $H_0T_0=I_0N_0V_0$ である。よって [1, (8)] から次の順に八つの恒等式を得る。

$$
\begin{aligned}
(1-t)HN-utJO&=IL,\\
HI+utBF&=(1-t)NQ,\\
JL-(1-t)AF&=tOP,\\
HI-utBF&=LZ,\\
JL+(1-t)AF&=2IS,\\
2FT&=AIO+BLN,\\
2JT&=(1-t)ABN+LOW,\\
2HT+utABO&=2INV.
\end{aligned}\tag{29}
$$

係数はすべてこの場所で整である。実際、[1, (11)] と有限標点での分割接触の消失から $u$ は単元である。零で規格化した因子の整性は、$T$ を除き、零での追跡接触から従う。$T$ については第六式で $F(0)=1$ と係数ノルムの乗法性を使う。同様に第三式から、$P$ の還元が零で消える場合にもその整性が従う。

$u$ を含め、次の26座標を使う。二次式 $Y$ の新しい一次係数を $y$ と書き、$L$ の場合は $\ell$ とする。下付きの 2 は新しい二次係数を表す。

$$
\begin{gathered}
A=1+at,\quad B=1+bt,\quad Y=1+yt+Y_2t^2\quad(Y=F,H,I,J,L,N,O),\\
Q=1+qt,\quad P=d+et,\quad Z=1+zt,\quad S=1+st,\\
W=1+wt,\quad V=1+vt,\quad T=1+mt+kt^2.
\end{gathered}\tag{30}
$$

元の因子について [1, (9)] から $rH_0=\lambda L_0$ および $pJ^\circ(1)=-\lambda I^\circ(1)$ を得る。後者には [1, (8)] の一での評価も使う。[1, (9)] の一次係数に関する二式をこれらの積で割る。元の余因子 $Q^\circ,P^\circ$ の傾きはいずれも 2 なので、次を得る。

$$
\begin{aligned}
2h-\ell&=q,\\
\big(2J'(1)I(1)-I'(1)J(1)\big)(d+e)&=eI(1)J(1).
\end{aligned}\tag{31}
$$

### 剰余体での二つの計算

九つの極により還元後は $a=b=0$ かつ各 $Y_2=0$ である。一での接触が零なので、各二次式について $1+y\ne0$ でもある。還元後も同じ文字を使う。70件では $W,V$ がともに無限遠で消えるため $w=v=0$ となる。別の5件では無限遠で $F$ の重複度が 2、$H$ の重複度が 1 なので $f=0$ かつ $h\ne0$ となる。残る1件は第1類である。

計算を再現するには、(29) の全係数と (31) の二式を使う。(29) の恒等式を上から順に数え、第 $j$ 式の左辺から右辺を引いた式の係数 $[t^r]$ を $(j,r)$ と書く。$(1,1)$ で $u$ を、(31) で $q$ を消去する。続いて次の順で $d,e,z,s,m,k,w,v$ を解く。

$$
(3,1),\ (3,2),\ (4,1),\ (5,1),\ (6,1),\ (6,2),\ (7,1),\ (8,1).\tag{32}
$$

ピボットはすべて $\pm1$ または $\pm2$ である。代入後に左列の条件を加える。$\mathbb Q[f,h,i,j,\ell,n,o]$ でこの変数順の次数付き逆辞書式順序を使う。各場合のグレブナー基底で右列の各多項式を割ると、余りは零となる。

$$
\begin{array}{c|l}
w=v=0 &(1+i)^2\\
f=0 &\ell(1+\ell),\quad o^2,\quad h-\ell+o/2
\end{array}\tag{33}
$$

第一行は $1+i\ne0$ に反する。第二行は $1+\ell\ne0$ により $o=\ell=h=0$ を強制する。これで75件を除く。

### 第1類と最初の非零係数

第1類の七つの二次式は無限遠で重複度 2 をもつ。従って七つの一次係数の還元はすべて零である。同じ代入で次の剰余点を得る。

$$
u=-1,\quad d=z=w=1,\quad s=v=-1/2,\quad
\text{all other coordinates zero}.\tag{34}
$$

局所環に戻る。座標ベクトルから (34) を引き、差の各成分の位数の最小値を $\delta$ とする。$a=1/A_0\ne0$ なので、これは正で有限である。一意化元 $\pi$ を固定する。座標 $x$ の差を $\pi^\delta$ で割った剰余を $x^*$ と書く。

これらの剰余からなる非零ベクトルは、(29) と (31) の38式の (34) におけるヤコビ行列の核に入る。行基本変形により階数は 23、自由座標は $\alpha=a^*,\ \beta=H_2^*,\ \rho=q^*$ となる。以下の成分を使う。

$$
\begin{gathered}
D=(F_2,I_2,L_2,N_2,O_2,k),\qquad D^*=0,\quad J_2^*=\beta,\\
\begin{aligned}b^*&=\alpha-2\beta/5,&f^*&=\alpha-\beta/5,\\
i^*&=2\alpha-6\beta/5,&\ell^*&=2\alpha+2\beta/5,\\
n^*&=2\alpha-8\beta/5-\rho,&o^*&=2\alpha-2\beta/5-\rho,\\
m^*&=4\alpha-7\beta/5-\rho,& e^*&=6\beta/5+\rho.
\end{aligned}\end{gathered}\tag{35}
$$

$D$ の各座標の位数は $2\delta$ 以上である。実際、その座標汎関数は核全体で消えるため、ヤコビ行列の行の有理線形結合である。対応する方程式の線形結合により、その座標は差の成分に関して二次以上の項で表される。

式 $(1,4)$ に一次項はない。$\pi^{2\delta}$ で割って還元すると $-H_2 n+J_2 o$ だけが寄与し、$\beta(o^*-n^*)=6\beta^2/5=0$ を得る。従って $\beta=0$ となる。

$D'=\overline{D/\pi^{2\delta}}$ と置く。$(2,3),(3,3),(4,3),(5,3),(7,3),(6,2)$ の一次項に現れるのは $D$ のみである。位数 $2\delta$ で $D'$ に関する正則な連立一次方程式を得る。$c=\alpha-\rho$ として、最初の四式から $N'_2=O'_2=F'_2+c^2$ と $I'_2=L'_2=F'_2+\alpha^2$ を得る。第五式が $L'_2=\alpha^2$ を与え、第六式で $k'$ が決まる。従って

$$
D'=\big(0,\alpha^2,\alpha^2,c^2,c^2,6\alpha^2-4\alpha\rho+\rho^2\big).\tag{36}
$$

$D$ の成分の差に重み 2 を、他の差に重み 1 を与える。$(2,4)$ は $ubF_2+H_2I_2+N_2q=0$ である。$(6,3)$ の左辺は $2(fk+F_2m)$ で、右辺は $iO_2+I_2o+a(io+I_2+O_2)+\ell N_2+L_2n+b(\ell n+L_2+N_2)$ である。

$u=-1+(u+1)$ と書くと、各単項式の重みは 3 以上となる。重み 3 の単項式が位数 $3\delta$ に寄与するには、各因子の位数が下限に達する必要がある。従って $\delta$ と $2\delta$ の間の位数から新たな係数は現れない。$\pi^{3\delta}$ で割り、(35) と (36) を用いて還元すると次を得る。

$$
\rho(\alpha-\rho)^2=0,\qquad
-2\alpha(4\alpha^2-5\alpha\rho+2\rho^2)=0.\tag{37}
$$

$\rho=0$ と $\rho=\alpha$ のどちらでも第二式が $\alpha=0$ を強制する。自由座標が三つとも消え、$\delta$ の選び方に反する。これで第1類も除かれる。

## 5　下位の行が1、2、3である10件

第2節のモニックな記法に戻る。第74～81類では最初の三行が同じ位数で、残る八行の共通位数より小さい。$H,J,I,L$ の無限遠の重複度は1。もう一つの零点は $H$ では一、$J$ では零、$I,L$ ではどちらの有限標点でもない。$N,O$ も有限標点に接触しない。$W,V$ は $-t,K$ に還元され、$Z,S$ の原始還元は順に $K,t$ に比例する。

### 無限遠の二通りの重複度

次の記号を用いる。

$$
\begin{aligned}(x_A,x_B)&=(\alpha,\beta),& (x_H,x_J)&=(d,d'),\\(x_I,x_L)&=(e,e'),& (x_N,x_O)&=(m,m').\end{aligned}\tag{38}
$$

最初の組を除き正である。第1、4行から $x_B+x_F<d+e$。従って $HI,LZ$ の原始還元は比例する。$K$ を消去すると $I,L$ の原始還元は互いに比例する一次式となる。

第74、76、78、80類の5件では $N,O$ の無限遠の重複度が共に2である。第1～3行から $HKN-tJO=\lambda IL$ の三項は同位数である。還元すると、両係数が非零の $K^2,t^2$ の線形結合が一次式の平方に比例する。左辺は基底 $K,t$ で階数2なので矛盾する。

### 両因子が単純に接触する場合

第75、77、79、81類の5件では $N,O$ が共に無限遠で単純に接触する。$\alpha,\beta$ は共に零または共に正である。後者では $\nu(W_0),\nu(V_1)<0$ なので、$W_0$ の恒等式とその鏡映から次を得る。

$$
2\alpha+e<2e',\qquad 2\beta+e'<2e.\tag{39}
$$

いずれも $\alpha<e'$、$\beta<e$。$2D=i+2b+O_\nu(0)=-\ell-2a+O_\nu(0)$ より $e=e'$、$2\max(\alpha,\beta)<e$、$2D\sim i\sim-\ell$、$\nu(i+\ell)\le\max(\alpha,\beta)$。順に第4、5行、第10、4行、第11、5行、第1、2行を比較する。

$$
\alpha+m'=\beta+m,\qquad x_F=\alpha+d'=\beta+d,\qquad d+m=d'+m'.\tag{40}
$$

従って $\alpha=\beta$、$d=d'$、$m=m'$。残る位数は次の通り。

$$
x_Z=x_S=d,\quad x_Q=x_P=d+e-m,\quad\Lambda=d+m-2e,\qquad m\ge e.\tag{41}
$$

不等式は $2D\sim i$ による。$Z',S'$ は傾きとする。$H/h,J/j$ は $K,t$ に還元されるので、$HI-tBF=LZ$ と $i\sim-\ell$ から $Z'\sim-h$。同様に $S'\sim-j$。$HKN-tJO=\lambda IL$ の原始還元の三次係数から $hn\sim jo$。

$Z'-S'=h-j+i-\ell+b-a-1$ から $e\le d$、$Z'$ の式から $\nu(f)\le d$。$m>d$ なら $Q_0$ の最大位数の項が $-2n$ だけとなり (41) に反する。よって $e\le m\le d$。

$m=e<d$ なら二つの傾きから $f\sim2h\sim2j$、従って $n\sim o$ となり $\nu(D)=m$ に反する。$m=e=d$ なら $f-2h-i$ と $f-2j-\ell$ の位数が $d$ 未満。従って $h-j\sim-i$、$\lambda\sim-i/2$ となり $\Lambda=0$ に反する。

### 傾きの再比較

$e<m\le d$ が残る。$x_Q<d$、$e<d$ なので $f\sim2h\sim2j$ となり、$Q_0$ から $2n\sim3h$。よって $m=d$ である。$h-j,D$ の位数は共に $d$ 未満なので $\Lambda=2d-2e<d$。元の三次係数を比較する。

$$
(h-j)n+jD=\lambda(i+\ell)+O_\nu(d).\tag{42}
$$

省略項は $N_0,H_0,J_0,O_0,h,n$ から生じる。右辺の位数は $d+e$ 未満で、$jD$ の位数は $d+e$。よって $h-j\sim-i/3$、$\lambda\sim i/6$。従って $e=2d/3$、$d+\alpha<2e$。

$HI-tBF=LZ$ と $JL-AFK=IS$ の二次係数を比較する。

$$
\nu(hi-\ell Z'),\ \nu(j\ell-i S')\le d+\alpha<2e.\tag{43}
$$

ここで $\nu(F_0)\le d+\alpha$ で他の項も同じ上界を満たす。$\nu(i+\ell)\le\alpha$ なので $\nu(Z'+h),\nu(S'+j)<e$。差をとると $\nu(2(h-j)+i-\ell)<e$ だが $2(h-j)+i-\ell\sim4i/3$。これで残る5件を除いた。第74、75類は各2件で、他の六類は鏡映で固定される。

## 6　最後の六つの鏡映類

第82～87類は $A$ が零に接触する向きにそろえる。零の語は $AFHIJLNZPSW$ に $Q$ が加わり得る。一で現れ得るのは $Q$ のみ。無限遠の語は $BFHIJLNO^2V$ に $Q$ が加わり得る。指数は重複度を表す。特に $\nu(a)<0$、$W_0,P_0$ は零に還元され、$\nu(o)<x_O$。

$u=x_B$、$d=x_J$、$l=x_L$、$e=x_I$ と置く。いずれも正。極線の一覧から次を得る。

$$
\begin{aligned}\nu(h)&=d+u-l,&\nu(f)&=d+e-l,&\nu(n)&=e+d-u,\\x_O&=d+l,&\Lambda&=2d-e,&x_V&=2u+l-2e,\\x_Z&=d+u+e-2l,&x_S&=d+l-e,&x_Q&<2u-l,\quad e<2l.\end{aligned}\tag{44}
$$

$F,H,N$ と $I,J,L,Z,S$ は傾きの位数が因子の位数に等しい。各狭義不等式は、差が各所属極線上で非負で、各一覧の少なくとも一本で正となることによる。従って $KNQ$ の位数は $HI$ より小さい。$HI+tBF=KNQ$ の先頭項の相殺から $hi\sim bf$ を得る。さらに次が成り立つ。

$$
2D=i+2b+O_\nu(0),\qquad V_0=-\ell-i-2b+O_\nu(0).\tag{45}
$$

### 位数を一つにそろえる

$u>e$ とする。$x_V>l$ なので (45) から $x_V=u$。$k=u-e$ と置くと $l=e-k$、$x_Z=d+3k$、$x_H=d+2k$、$x_F=d+k$。$i$ の位数が $u$ 未満なので $Z'=h+i-f+b$ から $x_Z=u$、よって $d=u-3k$。$\nu(n)=d-k<u$ と (45) から $\nu(o)=u$。$P_0$ で $j,\ell,f$ はいずれもこれより位数が小さく矛盾。

$u<e$ とする。$x_V<l$ から $l=e$、$\ell\sim-i$。(44) より $x_H=d+u-e<d$、$x_F=d$、$\nu(n)=e+d-u>d$、$x_Q<2u-e<u$。$d>u$ なら $\nu(n)>\max(d,e)$ なので $Q_0$ の最大位数の項は $-2n$ のみとなり、$x_Q<u$ に反する。従って $d\le u<e$。(45) より $\nu(D)=e>\max(x_H,d)$ なので $\Lambda=e$ となり、$\Lambda=2d-e<e$ に反する。

以後 $u=e$。$l>u$ なら $x_S>d>x_F$。$S'=j+\ell-f+a+1$ から $x_S=l$、$d=u$。すると $P_0$ から $2o\sim\ell$ だが $\nu(n)=u$ なので (45) に反する。

$l<u$ なら $x_Z>x_H=x_F>d$ なので $Z'$ から $x_Z\le u$。$P_0$ の式より $\nu(o)<u$ であり $\nu(n)=d<u$。従って $i\sim-2b$、$Z'\sim-b$。よって $x_Z=u$、$d=2l-u$、$x_H=x_F=l$。$x_S<d$ より $f\sim\ell$ で $P_0$ から $o\sim\ell$。$hi\sim bf$ より $f\sim-2h$。従って $D\sim-\ell$、$\lambda\sim3h$ となり $\Lambda=2d-u<l$ に反する。

$u=e=l$ となった。$x_H=x_F=x_N=d$。$d>u$ なら (45) から $\Lambda\le d<2d-u$。$d<u$ なら $P_0$ により $2o\sim\ell$ なので $\Lambda=u>2d-u$。従って $d=u$ でもある。

### 変数変換後の還元

$t=bs$ とし、各分割因子を $b$ の次数乗で、$Q,P,W,V,\lambda$ を $b$ で割る。$Z,S$ は傾きの位数がいずれも $u$ で、定数項の位数はそれより小さいため、$Z(bs)/b^2$ と $S(bs)/b^2$ を用いる。零に接触する六二次因子の定数項の位数は $u$ 未満である。$O$ の定数項の位数は $2u$、(45) から $\nu(o)\le u$ である。還元後も同じ文字を使う。

$$
\begin{aligned} A=G=K&=s,\quad B=s-1,&Y&=s(s+y)\quad(Y=F,H,I,J,L,N),\\ O&=s^2+os+c,&\lambda&=h-j+n-o,\\ Q=P&=2s,\quad W=-s,&V&=s-\ell-2(n-o),\\ Z&=(h+i-f+1)s,&S&=(j+\ell-f)s.\end{aligned}\tag{46}
$$

ここで $c,\ell$ は非零で、$x_Q<u$ を用いた。$Q,P,W$ と $HI+GBF=KNQ$、$JL+AFK=GOP$ の低次係数から次を得る。

$$
\begin{gathered} f=hi,\qquad j=h-3-\ell,\qquad 2c=j\ell,\\2n=h+i+hi-1,\qquad 2o=hi+h-3.\end{gathered}\tag{47}
$$

(46)～(47) を [1, (8)] の最初の五式（左端の積が順に $HKN,HI,JL,HI,JL$）に代入し、全係数をとる。有理数体上、変数順 $i,\ell,h$ の次数逆辞書式順序による被約グレブナー基底は次となる。

$$
\left\{\ell^2+3\ell+(9-5h)/4,\ (h-1)\ell,\ h^2-14h/5+9/5,\ i-\ell\right\}.\tag{48}
$$

従って $h=1$、$\ell=i$、$i^2+3i+1=0$。変数変換前に $FT,HT$ の式から $T$ を消去する。$b^7$ で割って還元すると次が残る。

$$
H(AIO-BLN)+ABGOF-INVF=0.\tag{49}
$$

左辺の $s^5$ の係数を $i^2+3i+1$ で割った余りは $-4i-1$。ところが $i=-1/4$ で二次式は $5/16$ となる。鏡映により12件すべてを除いた。

### 定理1の証明

第3～6節で必須の共通極における全割当を排除した。これは超越次数1のもとで [1, 定理1] に矛盾する。[5, 定理1] の上界により $\operatorname{trdeg}_{\mathbb Q}k=0$。規格化係数はすべて実代数的であり、特に [5, (3)] の五座標は代数的である。

この五座標への像は半代数的で、各点は規格化ラベル付き実現を一意に定める [5, 第1、5節]。各座標への射影は直線上の可算な半代数的集合である。正の長さの区間を含まないため有限であり、像はこれら五つの有限集合の積に含まれる。超越次数零の場合の単根性を仮定せずに有限性が従う。

## 7　二つの境界成分上の残存交差

次数の評価に超越次数の仮定は不要である。$\mathbb C$ 上で [1, 第7～8節] の次数評価モデルを用いる。二つの特別な三次切断の後の七次元射影閉包は次数が高々 $117$ である [3, 第7節]。[1, (48)～(52)] の座標 $(z,a,b,f,h,i,X,j,\ell,Y,n,o,r,p)$ を用いる。$\lambda YI_1\ne0$ の範囲では、$z=0$ を含めて六式 $k_1,k_2,X_1,X_2,D_0,D_1$ がスキームとしての閉包を定める [3, (50)～(51)]。次の式を用いる。

$$
\begin{aligned}
 I_1&=X+i+z,&\lambda&=h-j-z+n-o,\\
 P&=j+\ell+f-a+z-2o,&Q&=h+i+f-b+2z-2n,\\
 X_1&=r^2Q-\lambda Yz,&X_2&=p^2P+\lambda I_1z.
\end{aligned}\tag{50}
$$

[1, 第7節] の四二次式 $u,e,v,w$ を可逆な線形結合で $q_1,\ldots,q_4$ に取り直す。続く切断には [1, (52)] の三次式系を用いる。以下の二つの計算では、選んだ方程式のうち $X_2$ 以外を先に解く。$X_1=0$ の上で $X_2=p^2P+(I_1/Y)r^2Q$ である。

### 三つの二次切断後の四次元平面

[4, (72)] の四次元平面 $E$ で次のように置く。

$$
\begin{gathered}
 a=b=n=o=r=p=i=\ell=z=0,\qquad f=1,\\
 T=(k_1,k_2,X_1,q_1,q_2,q_3,D_0,D_1)^{\mathsf T},\qquad
 y=(b,n,o,r,p,i,\ell,z).
\end{gathered}\tag{51}
$$

自由座標は $h,j,X,Y$。閉包の六式と四二次式はすべて $E$ 上で恒等的に消え、$d=\partial_a+\partial_b$ に沿う微分もすべて消える。$M=T_y|_E$、$m=\det M$ と置く。$m\ne0$ のところで四つの自由座標を固定し、$T=0$ を $a$ の形式級数で解く。第1座標ベクトルを $e_1$ とすれば、次を得る。

$$
\begin{aligned}
 y&=ae_1+a^2v_2+O(a^3),&v_2&=-M^{-1}(d^2T)|_E/2,\\
 X_2&=a^4g,& g|_E&=(j+1)p_2^2+(X/Y)(h+1)r_2^2,\\
 q_4&=a^2c,& c|_E&=(d^2q_4)|_E/2+(q_4)_y|_E\,v_2 .
\end{aligned}\tag{52}
$$

$r_2,p_2$ は $v_2$ の対応する成分である。実際、$r,p$ は二次以上で始まり、$E$ のこの座標系では $P=j+1$、$Q=h+1$、$I_1=X$ である。

二次式の順序の標本として $(e,v,w,u)$ を用いる。三つの補助超平面で $E$ を切り、次の直線を得る。

$$
\begin{gathered}
 (h,j,X,Y)=(x,3+5x,7+11x,13+17x),\\
 L(x)=\frac{m^2 g|_E}{XY^2(h-j)^4}.
\end{gathered}\tag{53}
$$

この直線上で $L$ は多項式となる。(52) から直接計算すると次を得る。

$$
\begin{gathered}
 \deg L=14,\quad [x^{14}]L=11\,881\,728\,000,\quad L(0)=35\,774\,388,\\
 \gcd\bigl(L,L'\,mXY(h-j)\,(m c|_E)\bigr)=1 .
\end{gathered}\tag{54}
$$

計算では $M$ の第 $k$ 列を $-(d^2T)|_E/2$ に置き換えた行列式が $m(v_2)_k$ を与える。four117.py で (54) を検査する。因子 $X,Y,h-j$ により、十四の単根はすべて閉包の座標系の範囲にある。

滑らかな五次元多様体 $T=0$ の上で、$E$ は $a=0$ で定まる。各根で $g|_E$ は直線に沿って単純に消え、$c$ は単元となる。従って $g=0$ は滑らかで $E$ と横断的に交わる。$X_2$ の因子から $4[E]$ を除いた残存因子は局所的に $g=0$ である。その上で第四の二次式は $a=0$ を重み2で切る。こうして得る境界の三次元成分の次数和は後述の理由により少なくとも14であり、第四の二次切断後の寄与は少なくとも $28$ となる。

### 四つの二次切断後の重複度2の二次超曲面

[3, (52)] の三次元成分 $\Sigma_1$ で次の座標系を用いる。

$$
\begin{gathered}
 z=r=p=i=\ell=f=n=o=0,\quad a=1,\quad b=x,\quad h=-j=x/(1-x),\\
 \lambda=2x/(1-x),\qquad P=1/(x-1),\qquad Q=-x^2/(x-1).
\end{gathered}\tag{55}
$$

自由座標は $x,X,Y$ である。十式と九三次式がすべて恒等的に消える。四二次式には元の基底を使える。次の行を示した列で微分した後、(55) に制限したヤコビ行列を $J_0$ とする。

$$
\begin{gathered}
 k_1,k_2,X_1,u,e,v,w,D_0,D_1,\\
 r,p,z,i,\ell,f,n,o,h,j .
\end{gathered}\tag{56}
$$

第1列、第2列を除いた最大小行列式にそれぞれ符号 $+,-$ を付け、$m_r,m_p$ とする。展開すると次を得る。

$$
\begin{aligned}
 \rho&=XY(2x^2-3x+1)+X(2x^2-x-3)+Yx,\\
 \pi&=XY(x^2-3x+2)-Xx^2+Y(3x^3+x^2-2x),\\
 m_r&=-8Y^2x^5\rho/(x-1)^3,\qquad m_p=-8XYx^4\pi/(x-1)^3 .
\end{aligned}\tag{57}
$$

$m_r\ne0$ のところで九式は形式座標 $r,x,X,Y$ をもつ滑らかな四次元多様体を定める。その上で $\Sigma_1$ は $r=0$ で定まる。符号付き小行列式から、そこで $\partial p/\partial r=m_p/m_r$ を得る。(50) に代入すると次を得る。

$$
X_2=r^2G,\qquad G|_{\Sigma_1}=\frac{X D}{Y^2 x^2\rho^2(x-1)},\qquad
 D=X\pi^2-Yx^4\rho^2 .\tag{58}
$$

[1, (52)] の三次式系の元 $C$ を $C=r c_1$ と書く。$J_0$ に $C$ の微分行を加えた行列式が非零なら商は単元である。$U_1(0)$ を斉次化したものを標本 $C$ とし、その行列式を $\Delta$ と書く。次の二つの補助超平面を選ぶ。

$$
X=2a+3b+5h,\quad Y=7a+11b+13h,\qquad W(x)=(x-1)^3D .\tag{59}
$$

代入後の $W$ は多項式となる。sigma117.py の計算により次を得る。

$$
\begin{gathered}
 \deg W=16,\quad [x^{16}]W=-47\,916,\quad W(0)=-1\,568,\\
 \gcd\bigl(W,W'\,x(x-1)XY\rho\pi\Delta\bigr)=1 .
\end{gathered}\tag{60}
$$

最大公約数の計算では約分後の分子を取る。分母も $W$ と互いに素である。従って十六点すべてが座標系の範囲にあり、$G|_{\Sigma_1}$ は補助切断上で単純に消え、一般の三次式に対し $c_1$ は各点で単元となる。

$C$ で切る前に [3, (55)～(56)] に従って $2[\Sigma_1]$ を除く。残存する三次元多様体 $G=0$ はこれらの点で滑らかで $r=0$ と横断的に交わる。その上で $C$ は $r=0$ を重み1で切る。これらの境界曲面は第一の一般三次切断後に少なくとも16を寄与する。

## 8　次数とファイバーの上界

### 切断の同時選択と局所重複度

(54) では固定した直線上で、二次式の取り直しをパラメータとして $g|_E=0$ を考える。示した分母が単元となる範囲で、この式は $x$ とパラメータについて正則である。相異なる十四の単根は空でないザリスキー開集合上で保たれる。実際、十四の変数に同じ方程式をそれぞれ課し、相異なること、微分の非消失、単元条件を課す。これらの変数に関する対角ヤコビ行列は可逆である。従ってパラメータ空間への射影はそこでエタールであり、像は標本を含む開集合となる。(60) では十六点は固定され、微分行を加えた行列式の非消失は $C$ に関する開条件である。

(53) と (59) の補助線形切断は数えた点で横断的である。実際の切断を許される一つの選択に固定し、同じ単根の議論で各補助線形切断を一般のものに動かせる。従ってこれらの点を通る境界成分の射影閉包の次数和はそれぞれ少なくとも14と16である。補助切断は次数の評価だけに用いる。

新たな中心では消去に使った八式または九式が最大階数をもつ。次の式 $X_2$ は得られた正則局所環で非零因子である。従って局所環での正則列の置換可能性により、それぞれ第三、第四の二次式までの方程式は実際の切断順でも正則列となる。どの段階までもそこで固有に交わる。完備化は局所長を保つ。どちらの計算でも、次の切断は残存サイクルだけに行う。局所座標では除いた因子と残存因子の方程式はそれぞれ $a^4,g$ と $r^2,G$ である。次の切断が除いた成分全体で消えても、これにより二つの寄与を区別できる。

### 境界寄与の集計

[1, 第8節] と同様に、規格化開集合に会う成分と、これから数える中心の一般点を通る成分を残す。第三の二次切断後に $4[E]$ を除く。第四の二次切断後に [4, (71)] の重み合計 $52$ の十四の三次元成分、[3, (56)] の寄与合計 $12$ の三つの二次超曲面、さらに (54) の新たな寄与を除く。この新たな中心では $f\ne0$ かつ $\lambda\ne0$ であり、三つの二次超曲面では $f=0$、十四の三次元成分では $\lambda=0$ である。

第一の一般三次切断後に [2, (46)～(52)] の重み12の平面、[1, (53)～(59)] の四つの残存平面、さらに (60) の曲面を除く。新たな曲面の一般点では (55) と (60) により $ab\lambda\ne0$ かつ $n=o=0$ である。従って $E$ に属さず、特に (54) で得た $E$ 内の三次元成分にも属さない。[4] の十四の三次元成分も除かれる。斉次方程式 $b=-2n$ は $\Sigma_2$ の射影閉包全体で、$a=-2o$ は $\Sigma_3$ の射影閉包全体で成り立つ [3, (52)]。従って両二次超曲面にもその上の従来の四平面にも属さない。[2, (46)] の平面では $a=b=0$ である。ここで関係する従来の控除は、(58) で既に考慮した $2[\Sigma_1]$ だけである。

束の超平面を一つ固定する。四二次切断後、この超平面内の開部分は次元2以下で、そこでの三次式系の基底集合は次元0以下である [2, 第8節]。その中の正次元成分をすべて固有に切るように第一の三次式を選ぶ。順序付き基底と三次式の選択のパラメータ空間が既約なので、従来の控除に必要な条件を含むすべての空でない開条件は同時に満たせる。超平面で切る前に開集合に会わない曲面を除く。すると最後の三次切断前に超平面は残した各曲面を固有に切る。

ベズーの定理により順に次の上界を得る。最後の上界は束の各ファイバーにも適用できる。

$$
\begin{aligned}
 2(8\cdot117-4)-52-12-28&=1\,772,\\
 3\cdot1\,772-12-4-16&=5\,284,\\
 B=3\cdot5\,284&=\boxed{15\,852}.
\end{aligned}\tag{61}
$$

### 定理2

五形式について定理1と同じ仮定の下で、規格化されたラベル付き実現集合 $\mathcal X$ と [1, 定理3] の射影に対し次が成り立つ。

$$
\begin{aligned}
 \#g^{-1}(\eta),\ \#q^{-1}(\eta)&\le 7B/2=55\,482,\\
 \#g^{-1}(1),\ \#q^{-1}(1)&\le 3B=47\,556,\\
 \#\pi_M^{-1}(\xi)&\le B=15\,852,\\
 \#\mathcal X&\le 9B/2=71\,334.
\end{aligned}\tag{62}
$$

定理1により $\mathcal X$ は有限である。追加控除はすべて $z=0$ 上なので、[1, (62)～(63)] の追加の三次切断と階数による評価を (61) に適用できる。特に、実現総数の評価に有限性を別途仮定する必要はない。定理2の証明を終える。

### 検証と結論の範囲

第5節で無限遠の接触が共に二重の割当は cones.tsv のデータ行816、818、820、822、824、共に単純な割当は817、819、821、823、825である。見出しの次を第1行とする。

同梱の検証プログラム code/replay.py により、分類、極線上の位数比較、消去、高次項、二つの交差計算を検査する。[1] の局所分類は入力として用いる。

> 該当する規格化実現が存在するかは未解決である。特に普遍的な不等式 $\deg\mathcal V\le18$ の証明には至っていない。

### 参考文献

1. Okino, K. (2026). Generative Structural Theory v3.116 — Common Pole Sets and Height Bounds for Five Binary Forms of Degree Nine. SD Lab LLC. DOI 10.5281/zenodo.25492388
2. Okino, K. (2026). Generative Structural Theory v3.115 — Sixteen Moving Roots for Five Binary Forms of Degree Nine. SD Lab LLC. DOI 10.5281/zenodo.25476455
3. Okino, K. (2026). Generative Structural Theory v3.114 — Two Classes of Stationary Roots for Five Binary Forms of Degree Nine. SD Lab LLC. DOI 10.5281/zenodo.25476445
4. Okino, K. (2026). Generative Structural Theory v3.113 — Fifteen Moving Roots for Five Binary Forms of Degree Nine. SD Lab LLC. DOI 10.5281/zenodo.25476422
5. Okino, K. (2026). Generative Structural Theory v3.98 — A Finite-to-One Projection to the Real Projective Line for Five Binary Forms of Degree Nine. SD Lab LLC. DOI 10.5281/zenodo.25416775
