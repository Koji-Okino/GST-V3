# Generative Structural Theory v3.116 — Common Pole Sets and Height Bounds for Five Binary Forms of Degree Nine

**確定版　和文証明**　2026年12月23日  
Koji Okino · SD Lab LLC · ORCID 0009-0003-9273-9813  
DOI 10.5281/zenodo.25492388

### 概要

零形式を含む相異なる五つの実二元九次形式の最大公約数を1とし、十個の三点ヴァンデルモンド積の最大公約数の次数が18を超えると仮定する。規格化係数体の超越次数が1の場合、残るのは16根が動く場合である。

> 二次因子 $F,H,J$ の係数の極の集合は一致する。$N,O$ の極の集合も一致し、前者の空でない部分集合となる。従って五つの因子すべてが極をもつ場所が存在する。

零、一、無限遠での還元を同時に比較する。非零で線形条件を満たす局所割当4,558件のうち、判定後に1,161件が残る。これから高さに関する12本の狭義不等式を得る。一方、追跡した接触の総和の等式は正の有理数重みで同時に満たせる。

### 次数上界

超越次数の仮定を外して、既に控除した境界二次超曲面上の四平面により基準次数を $16\,152$ に下げる。各平面の局所長3のうち2は控除済みである。

## 1　極の集合の一致

概要の五形式に対し次を仮定する。

$$
\mathcal V=\gcd_{i<j<k}\big((F_i-F_j)(F_i-F_k)(F_j-F_k)\big),\qquad\deg\mathcal V>18.\tag{1}
$$

[1, 第1節] により $\deg\mathcal V=19$。分割根では五つの値が二ブロックをなす。小さい側のブロックにより因子を表示する。異なる因子は互いに素であり、次数は次の通り。

$$
\begin{array}{c|cc|cccccccccc}X&A&B&F&G&H&I&J&K&L&M&N&O\\\hline \text{block}&1&2&12&13&14&15&23&24&25&34&35&45\\d_X&1&1&2&1&2&2&2&1&2&1&2&2\end{array}\tag{2}
$$

$G,K,M$ を $0,1,\infty$ に固定し、有限因子をモニックにする。残る16係数が $\mathbb Q$ 上生成する体を $k$ とする。第6節まで $\operatorname{trdeg}_{\mathbb Q}k=1$ を仮定する。[1, 定理1] により全根が単根で、$\mathcal D=\{A,B,F,H,I,J,L,N,O\}$ の九因子の根はいずれも $\mathbb Q$ 上超越的である。

$\overline{\mathbb Q}$ 上で $\overline{\mathbb Q}k$ を関数体とする滑らかな射影曲線をとる。$Y$ の係数の少なくとも一つが極をもつ場所の集合を $\mathcal P_Y$ とする。

### 定理1

$$
\boxed{\begin{gathered}
\varnothing\ne\mathcal P_N=\mathcal P_O\subseteq
\mathcal P_F=\mathcal P_H=\mathcal P_J,\\
\mathcal P_A\subseteq\mathcal P_L,\qquad \mathcal P_B\subseteq\mathcal P_I .
\end{gathered}}\tag{3}
$$

等号は集合に関するものであり、極位数の一致は主張しない。第2～5節で証明し、第6節で高さの狭義不等式を導く。

### 接触と高さ

場所 $v$ で $\nu=-\operatorname{ord}_v$、$\nu(0)=-\infty$ とする。還元で $t$ の次数が落ちても因子 $Y$ の元の斉次次数を用いる。関数体で評価値が非零の標点 $C$ に対し次を置く。

$$
\begin{aligned}
x_Y&=\max_i\nu([t^i]Y),& u_{CY}&=x_Y-\nu(Y(C)),\\
\mathcal S_C(Y)&=\{v:u_{CY}>0\},& h_Y&=\sum_v x_Y(v)=\sum_v u_{CY}(v).
\end{aligned}\tag{4}
$$

最後の等号は積公式による。$Y$ を位数 $x_Y$ の係数で割り還元する。原始還元の $C$ での重複度 $\delta_{CY}$ が正であることと $u_{CY}>0$ は同値。$Y\in\mathcal D$ ではモニック性より $u_{MY}=x_Y$ かつ $\mathcal S_M(Y)=\mathcal P_Y$。非定数係数があるので各 $h_Y$ は正。

### 有限標点での結論

定理1の証明から零での次の関係も得る。

$$
\begin{aligned}
\mathcal S_G(I)=\mathcal S_G(N)&\subseteq\mathcal S_G(F)\subseteq\mathcal S_G(J),\\
\mathcal S_G(L)&\subseteq\mathcal S_G(H)\cap\mathcal S_G(I),\\
\mathcal S_G(A)&\subseteq\mathcal S_G(F).
\end{aligned}\tag{5}
$$

$t\mapsto1-t$ と置換 $(12)(34)$ の鏡映で一での主張を得る。$G,K$ および $A,B$、$H,J$、$I,L$、$N,O$ がそれぞれ入れ替わる。特に $h_L>0$ から $F,H,I,J,L,N$ の六因子が零で同時に正の接触をもつ場所が存在する。この場所と (3) の共通極は別の場所でもよい。

## 2　十一射影

第5形式を差し引いて省き、$\mathbf F=(x,y,z,w)^{\mathsf T}$ を無限遠で $(0,0,1,1)^{\mathsf T}$ に規格化する。因子 $Y$ の根での値は5を含まないブロックの指示ベクトル $e_Y$ に比例する。左列は中央の因子の積に右列を掛けたものに等しい [2, (3)～(5)]。アフィン式では $G=t$、$K=t-1$、$M=1$ とする。

$$
\begin{array}{c|l|c}r_j\mathbf F&\Pi_j&\text{factor}\\\hline w&ABFGJO&1\\ z&ABFHKN&1\\ z-w&ABFILM&\lambda\\ z-y&AHIJO&1\\ w-x&BHJLN&1\\ z-y+w&AJKNO&Q\\ z-y-w&AJLMO&Z\\ w-x+z&BGHNO&P\\ w-x-z&BHIMN&S\\ x-y-w&FHLO&W\\ x-y+z&FIJN&V\end{array}\tag{6}
$$

$A=t-a$、$B=t-b$ とする。$F,H,I,J,L,N,O$ の一次係数を $f,h,i,j,\ell,n,o$ と書く。六つの余因子の斉次次数は1である。

$$
\begin{aligned}D&=n-o,\qquad \lambda=h-j-1+D,\\ Q&=2t+h+i+f-b+2-2n,\\ P&=2t+j+\ell+f-a-1-2o,\\ W&=-t+i+2b+1-2D,\qquad V=t-\ell-2D-2a,\\ {}[t]Z&=h+i-f+b,\qquad [t]S=j+\ell-f+a+1.\end{aligned}\tag{7}
$$

### 二端点の恒等式

[2, (5)～(6)] を用いる。多項式 $T$ は高々二次。鏡映で $Q,P$、$Z,S$、$W,V$ が符号を除き交換される。行番号の置換は $(1\,2)(4\,5)(6\,8)(7\,9)(10\,11)$ である。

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

### 41個の座標

$Y_g=\nu(Y_0)$、$Y_k=\nu(Y_1)$ と置く。従って $Y_g=x_Y-u_{GY}$ であり、一でも同様である。$\Lambda=\nu(\lambda)$ とすると [1, (9)～(11)] は次の形となる。

$$
\begin{aligned}
 J_g+L_g&=A_g+F_g,& H_k+I_k&=B_k+F_k,\\
 A_g+O_g&=B_g+N_g-I_g+L_g,\\
 B_k+N_k&=A_k+O_k-L_k+I_k,\\
 \Lambda&=N_g-I_g+H_g-L_g=O_k-L_k+J_k-I_k .
\end{aligned}\tag{11}
$$

$$
\begin{aligned}
 (Q)_g&=H_g-N_g+I_g,&(P)_k&=J_k-O_k+L_k,\\
 W_g&=2A_g+I_g-2L_g,& W_k&=A_k+I_k+J_k-L_k-F_k,\\
 V_g&=B_g+L_g+H_g-I_g-F_g,& V_k&=2B_k+L_k-2I_k,\\
 S_g&=A_g+F_g-I_g,& S_k&=J_k+L_k-I_k,\\
 Z_g&=H_g+I_g-L_g,& Z_k&=B_k+F_k-L_k .
\end{aligned}\tag{12}
$$

$\mathcal D$ の分割因子と $Q,P,W,V$ は $x_Y=u_{MY}$ とし、残り二つは $x_Z=Z_g+u_{GZ}$、$x_S=S_g+u_{GS}$ とする。(11) の第一の表示で $\Lambda$ を定めると端点等式は13本残る。

$r_j\mathbf F$ の係数極位数を $\tau_j$ とする。第 $j$ 行の余因子を $R_j$ とし、なければ1とする。固定因子の係数極位数は零で、自身の標点以外での接触も零である。$\mathbf F(C)=\kappa_C e_C$ と書き、係数ノルムの乗法性と評価から次を得る。

$$
\begin{aligned}
\tau_j &=\mathbf1_{j=3}\Lambda+x_{R_j}+\sum_{Y\in\Pi_j}x_Y,\\
D_C=\nu(\kappa_C)&=\tau_j-u_{CR_j}-\sum_{Y\in\Pi_j}u_{CY}\qquad (C\notin\Pi_j).
\end{aligned}\tag{13}
$$

各標点で $D_C$ の最初の適用可能な表示を他の表示から引く。先の13式と合わせて $Eu=0$ を得る。非零行27、階数13、列数 $14+14+13=41$。

## 3　三標点での列挙

(6) の行 $r_j$ に [1, 第3節] を適用する。有理線形包に入る全行を含む集合を平坦集合と呼ぶ。有理線形結合の係数極位数は各項の最大値以下なので、$\tau_j$ の下位集合は平坦である。空でない真の下位集合を小さい順に旗 $D_1,\ldots,D_q$ とする。隣り合う水準の正の差を $\gamma_b$ とすれば次を得る。

$$
\Delta_j=\tau_j-\tau_1=\sum_{b=1}^q(\mathbf1_{1\in D_b}-\mathbf1_{j\in D_b})\gamma_b\qquad (2\le j\le11).\tag{14}
$$

階数別の空でない真の平坦集合数は $11,39,38$、長さ0から3の旗の数は $1,88,392,353$。$E$ の基底に $\Delta_j$ を新変数とする10本の定義式を加える。省く標点の接触列の左核により消去する。(14) の代入前の階数は次の通り。

$$
\begin{array}{c|rrrr}
\text{marks kept}&G&K&M&GKM\\\hline
\text{rank}&8&8&7&23
\end{array}\tag{15}
$$

一標点ずつ、消去する接触の符号を自由にする。残す接触と段差について非負象限と等式の交わりをとる。短い旗は長さ3へ延長できる。追加の段差を零にする操作は面への制限であり、その面上の極線がちょうど残る。

等式を一つ加えるごとに、その上の極線を残す。両側の一対の台の和集合に第三の極線の台が含まれなければ、等式を満たす正結合を原始化して加える。面は零座標で決まるため、これが二次元面の判定となる。極線を足すことで台の任意の和集合が得られる。逆に非負結合の台は正の係数で使った極線の台の和集合である。正の段差から旗を読む。

### 同じ水準での重複度

正接触に1を与え、二次式には2も許す。追跡外の余因子は0または1とする。標点 $C$ における原始化した行の還元の重複度は次の通り。

$$
a_j(C)=\mathbf1_{C\in\Pi_j}+\sum_{Y\in\Pi_j\cap\mathcal D}\delta_{CY}+\delta_{CR_j},\qquad \delta_{C,1}=0.\tag{16}
$$

旗の両端に空集合と全体を加える。連続する $D\subsetneq D'$ と各整数 $k$ に対して次を課す。

$$
D\cup\{j\in D'\setminus D:a_j(C)>k\}\quad\text{is a flat}.\tag{17}
$$

水準内を共通のスカラーで規格化する。下位行は消え、表示した線形包に入る行の還元は $k$ を超える重複度で消える。$D'$ の外の行は線形包に入らない。九次形式で変化する閾値だけ調べればよい。

$$
\begin{array}{l|rrr}
 &G&K&M\\\hline
\text{distinct tracked supports}&7055&7055&4613\\
\text{flag and multiplicity pairs}&19345&19345&29826
\end{array}\tag{18}
$$

上段は旗をまたいで重複を除く。下段では各閾値の行集合ごとに (17) を満たす旗を先に求め、台を許す旗と交わらせる。同じ旗をもつ三点を結合し、余因子も含め各因子に $\sum_C\delta_{CY}\le\deg Y$ を課す。147本の旗にわたり4,588件を得る。

## 4　同時正値性と平面の上界

指定した接触と旗の段差だけを座標に残し、同時に極線を求め直す。16件は残す座標が空である。これは追跡接触がすべて零の場合で (4) の接触総和に寄与しないので別扱いとする。空でなければ各座標がある極線で正となることを課す。14件が失格し、4,558件残る。

このとき全極線の和は全座標で正。逆に全座標正の解からこの和の十分小さい正倍を引き、残りを極線分解する。従って全極線を正の重みで使って表せる。線形形式 $b$ に次の判定を使う。

$$
\bigl(\min_{\rho} b(\rho)\ge0,\quad\max_{\rho} b(\rho)>0\bigr)
\ \Longrightarrow\ b(u)>0.\tag{19}
$$

### 最初に使える水準

12個の指示ベクトルについて $[-2,2]^4$ 内の非零整数法線が消す集合 $\Pi$ のうち階数3を残すと45平面を得る。低い方から行を加え、その法線を初めて線形包に含む水準の位数を $\theta_\Pi$ とする。$C\notin\Pi$ なら次が必要である。

$$
D_C+\sum_{Y\in\Pi\cap\mathcal D}u_{CY}\le\theta_\Pi.\tag{20}
$$

各根が単根なので射影は平面上の分割因子の積で割り切れる。残る商の接触は非負。行の線形包から射影の係数極位数の上界を得る。[1, (25)] をこのように強める。水準を低い順に、各水準で平面のラベル列を辞書順に、各平面で標点を $G,K,M$ の順に調べる。最初の違反だけを数えると内訳は $653+593+187=1\,433$ 件となる。このうち168件は $G,K$ の両方で違反する。

### 三標点での微分

局所変数を順に $t,t-1,1/t$ とする。無限遠では本来の斉次次数で多項式を反転する。$U_C=\mathbf F'(C)/\kappa_C$、追跡因子に $L_Y=Y'(C)/Y(C)$ と置く。関数体を付値環で割った加法群を定数体上のベクトル空間として次を用いる。

$$
r_jU_C=\begin{cases}
(r_je_C)\sum_{Y\in B_j}L_Y&C\notin\Pi_j,\\
L_{\Pi_j}&C\in\Pi_j,
\end{cases}\qquad B_j=(\Pi_j\cap\mathcal D)\cup(\{R_j\}\setminus\{1\}).\tag{21}
$$

第二行は新しい座標の定義。第一行は対数微分から従い、固定因子の対数微分は定数として消える。代表元の極位数の上界は次の通り。

$$
b_Y=u_{CY},\qquad b_{\Pi_j}=\tau_j-D_C-
\sum_{Y\in B_j\ \text{tracked at } C}u_{CY}.\tag{22}
$$

$b_Y>0$ では原始還元の微分から重複度1なら等号、2なら狭義。標点を含む行では固定単根の微分だけが寄与する。追跡外の余因子の還元が標点で消えるときだけ行の上界は狭義で、それ以外は等号。

(21) の有理解空間に座標汎関数を制限する。正の上界を達成する対象が、上界の小さいもの、または上界が同じで達成しないものの線形包にあれば除く。その和に整な項を足しても必要な極位数に達しない。接触が零なら対数微分は整なので、その剰余類は零である。空集合の線形包は零空間である。この判定で1,651件を除く。

### 前版から用いる二つの還元

まず零で [1, 補題2] を用い、一でも鏡映して用いる。証明に必要なのは (8)～(10) と次の条件だけである。ここに $d>0$。

$$
\begin{aligned}
 u_{GY}=d,\quad \delta_{GY}&=1 &&(Y=F,H,I,J,L),\\
 u_{GY}&=0 &&(Y=A,B,N,O,W,V),\\
 x_B+x_F&=x_H+x_I .
\end{aligned}\tag{23}
$$

実際、$\operatorname{ord}\rho=d$ として $t=\rho s$ と変換し、各因子を定数項で割る。$\rho B_0F_0/(H_0I_0)$ の剰余 $u$ は非零。五つの二次式は一次式に還元される。$T$ に $F_0/(A_0I_0O_0)$ を掛けて規格化すると次を得る。

$$
\begin{gathered}
 H-usJ=IL,\qquad HI+usF=Q,\\
 FT=I+L,\qquad JT=1+L,\qquad HT=-us+2I .
\end{gathered}\tag{24}
$$

規格化した $F$ と $(1-\rho s)N$ の定数項が単元なので、べき級数の除法により変換後の $T,Q$ は整である。[1, (32)～(36)] の通り第三式で $T=2$ となり、$[s^2](HI+usF)=-u^2/2$ は一次以下の $Q$ と矛盾する。両端で各30件を除く。

次に分割因子では $L$ だけが極をもち、$x_Z=-x_L$、$u_{GL}>0$ とする。[1, (41)～(42)] と同じく、$L/\ell,V/\ell,\ell Z$ は順に $t,-1,Z'$ に還元され、$Z'\ne0$ である。(6) の第5行と第11行の和は第1行と第4行の和に等しい。$\ell$ で割って還元し、$JN$ を消去すると $FI=tBH$ を得る。$HI-tBF=tZ'$ から $FZ'=B(H+F)(H-F)$。次数から $H-F$ は非零定数なので、$F$ は $tB$ を割る。$F=tB$、$I=H$、$H(0)=F(0)=0$ となり矛盾する。鏡映と合わせ $12+12$ 件を除き1,390件が残る。

### 48個の線形形式

今度は関数体そのもので計算する。1、$a,b$、二次式の七つの一次係数と七つの定数項、$r,p$ の19個を座標にとる。(7) により次の有理線形形式を作る。

$$
\begin{array}{l|r}
1,r,p,\lambda&4\\
Y_0,Y_1\quad (Y\in\mathcal D\cup\{Q,P,W,V\})&26\\
Y'(0),Y'(1)\quad(Y=F,H,I,J,L,N,O)&14\\
h-r,\ j+2-p,\ [t]Z,\ [t]S&4
\end{array}\tag{25}
$$

最初の四つの位数は $0,H_g-Q_g,J_k-P_k,\Lambda$。評価は追跡位数を用いる。$GP,KQ$ は重複度0なら $x_Y$ を達成し、1なら狭義。$Z,S$ の傾きには $M$ で同じ規則を使う。

微分は $x_Y$ 以下。原始二次式がその端点または無限遠で単根なら等号、二重根なら狭義。それ以外は弱い上界だけを使う。これは平行移動した二次式の一次項から従う。(9) により $\ell$ と $i+2$ から次へ達成の有無も移す。

$$
\nu(h-r)=\Lambda+\nu(\ell)-\nu(r),\qquad
\nu(j+2-p)=\Lambda+\nu(i+2)-\nu(p).\tag{26}
$$

位数が確定した形式は、それより位数の小さい形式の有理線形包に入らない。今度は対象の位数が非正でもよい。(19) と同値上界の狭義判定により207件を除き、1,183件が残る。

## 5　三種類の例外配置

1,183件から無限遠の分割因子の台により22件を取り出す。表は鏡映を除いた代表。三標点の列には余因子を含め、第二の重複度を指数で示し、固定因子を省く。初めの二行の旗は $\{2,10\}$ のみ、第三行は $\{2\}$ のみである。

$$
\begin{array}{c|ccc|r}
\text{split poles}&G&K&M&\text{rays}\\\hline
J&BI^2JLNOQZ&AN&JP&1\\
J&BI^2JLNOQZ&AFHLNOSWV&JP&3\\
JLO&AFH^2I^2JLNOQZ&-&JLOPSWV&6\\
ABILNO&-&-&ABILNOWV&1
\end{array}\tag{27}
$$

最終行の旗は空で、この行だけ $GP,KQ,MZ,MS$ の四つの追加重複を独立に許す。これで鏡映で閉じた16件。初めの三行は鏡映を含め6件を与える。(19) により、(28) と (35) の狭義不等式は同時極線をすべて正の重みで使った結合に対して成り立つ。個々の極線では等号もあり得る。

### J 単独の極

初めの二行で $d=\operatorname{ord} b=u_{GB}$ と置く。次が成り立つ。

$$
\begin{gathered}
u_{GY}=d>0\quad(Y=B,J,L,N,O,Q,Z),\\
u_{GI}=\Lambda=x_J=x_S=x_P=2d .
\end{gathered}\tag{28}
$$

上線を還元とする。重複度から $\bar A=t-1$、$\bar B=t$、$\bar N=t(t-1)$、$\bar I=t^2$、$\bar L=t(t-c)$、$c\ne0$。$J$ は零と無限遠を単純に通るので $\overline{b^2J}=ut$、$u\ne0$。

### 二段階の還元

(7) で $b^2\lambda$ と $b^2P$ の還元に寄与するのは一次係数 $j$ だけ。(8) の第一式に $b^2$ を掛けると $\bar O=\bar L$。従って (7) より $V_0$ の還元は $-c$ となる。$JL-AFK=IS$ から下の最後の等号を得る。

$$
\overline{b^2\lambda}=-u,\qquad \overline{b^2P}=u,\qquad
\overline{b^2S(t)}=u(t-c).\tag{29}
$$

次に $t=bs$ と置く。(34) まで、以下の小文字は剰余を表す。追跡位数から次を得る。

$$
\begin{aligned}
\overline{bJ(bs)}&=us+v,&\overline{N(bs)/b}&=n-s,\\
\overline{L(bs)/b}&=l-cs,&\overline{O(bs)/b}&=o-cs,\\
\overline{F(bs)}&=f,&\overline{H(bs)}&=h .
\end{aligned}\tag{30}
$$

(30) の六つの定数項は非零。$JL-AFK=IS$ の置換後の左辺は整で、$b^2S(bs)$ の還元は $-uc$。係数ノルムの乗法性から $I(bs)/b^2$ は整であり、還元を $R=s^2+is+D$ とする。$x_I=0$ と $u_{GI}=2d$ より定数項 $I_0/b^2$ は単元で、$D\ne0$ である。$HKN-tJO=\lambda IL$ を $b$ で割り、$JL\pm AFK$ の両式を用いる。

$$
\begin{aligned}
-h(n-s)-s(us+v)(o-cs)&=-uR(l-cs),\\
(us+v)(l-cs)+f&=us(o-cs),\\
(us+v)(l-cs)-f&=-ucR .
\end{aligned}\tag{31}
$$

### 変換後の式の矛盾

(31) の後二式の定数項と一次項を比べて次の四式を得る。

$$
vl=-f,\qquad cv=u(l-o),\qquad ci=-o,\qquad cuD=2f.\tag{32}
$$

第一式の二次係数は $cv-uo+ul-uci=0$ と同値。従って $cv=-ul$ から $o=2l$、$cf=ul^2$。一次係数は $h-ov+uil-ucD=0$。(32) を用い、さらに定数項を比べると次を得る。

$$
h=2f,\qquad hn=uDl.\tag{33}
$$

一次係数では $-ov=2f$、$uil=-2f$、$-ucD=-2f$。ここで (29) の多項式 $u(t-c)$ から、拡大した後の還元 $-uc$ を使う点に注意する。

$aO_0=brL_0$ と $\bar a=1$ により $\overline{br}=o/l=2$。$N_0=-rI_0$ から $n=-2D$、(33) から $ul=-2h$。(10) の第二式を $b^2$ で割る。$B_0=-b$ なので次を得る。

$$
-cfD=2lh,\qquad f^2=-ulh=2h^2.\tag{34}
$$

> 標数零で $h=2f\ne0$ と矛盾する。別検算では (31) の係数、$Do+nl$、$-cfD-2lh$ および補助変数 $m$ による $mDlchfu-1$ を用いる。有理数体上の被約グレブナー基底は $\{1\}$ である。

これで二件とその鏡映二件を除く。以下、小文字を元の意味に戻す。

### J、L、O の三極

(27) の第三行の六極線から次を得る。

$$
\begin{gathered}
d=x_J=\Lambda>e=x_L=x_O>0,\\
x_W=d-e,\qquad x_V=e,\qquad x_S=d+e .
\end{gathered}\tag{35}
$$

無限遠で単根なので $\nu(o)=\nu(\ell)=e$。$W$ の極項は $2o$ のみなので $d-e=x_W=e$、従って $d=2e$。最後の等式には極線上の比較に加えて (7) を用いた。$h$ は整であり、$2r(h-r)=\lambda\ell$ より $\nu(r)=3e/2$。通常の位数に戻し $\alpha=\operatorname{ord}a>0$、$H_*=\operatorname{ord}H_0$ と置く。$W,V,S$ は零で接触しないから (9)～(10) で順に次を得る。

$$
\begin{aligned}
\operatorname{ord} L_0&=H_*+e/2,&\operatorname{ord} I_0&=2H_*-2\alpha,\\
\operatorname{ord} F_0&=2\alpha+3e/2,&H_*&=5\alpha/2+9e/4,\\
\operatorname{ord} N_0&=3\alpha+3e,&\operatorname{ord} Q_0&=H_*+3e/2 .
\end{aligned}\tag{36}
$$

具体的に $rH_0$ と $W_0L_0^2$ が第一行を与える。$V_0$ の式で $F_0$ の位数、$S_0$ の式で $H_*$ が決まる。$HI+tBF=KNQ$ の一次項を比較する。

$$
hI_0+iH_0+B_0F_0=N_0Q_0-nQ_0-2N_0.\tag{37}
$$

$h,i,n$ は整で $B_0$ は単元。(36) から $B_0F_0$ だけが最小の位数となり矛盾する。鏡映と合わせ三極の二件を除く。

### 追跡した有限接触がない六極

(27) の最終行では16件の各々に同時極線が1本ある。ある $d>0$ について位数は次の通り。

$$
\begin{gathered}
x_Y=d\quad(Y=A,B,I,L,N,O,W,V),\qquad\Lambda=-d,\\
x_Y=0\quad(Y=F,H,J,Q,Z,P,S).
\end{gathered}\tag{38}
$$

$N$ は無限遠で単根なので $\nu(n)=d$。$\lambda,[t]Z,[t]S,Q_0,P_0$ を $n$ で割り (7) で還元すると (38) より消える。$o,i,\ell,a,b$ を $n$ で割った剰余をプライムで示すと次となる。

$$
o'=1,\quad i'+b'=0,\quad \ell'+a'=0,\quad i'-b'=2,\quad \ell'-a'=2o'.\tag{39}
$$

よって $i'=\ell'=o'=1$、$a'=b'=-1$。$A/n,B/n$ はともに1に、$I,L,N,O$ はそれぞれ $n$ で割るとモニック一次式に還元される。(8) より次を得る。

$$
\frac{FT}{n^3}=\frac A n\frac I n\frac O n-\frac B n\frac L n\frac N n.\tag{40}
$$

還元で二つの最高次項が相殺される。左辺は整で還元は高々一次。$F$ は整なモニック二次式なので $T/n^3$ は整で還元は零である。

> 一では (8) より $J_1T_1/n^3=L_1O_1W_1/n^3$。左辺は零に還元される。右辺は $L,O$ が一で接触せず $\overline{W_1/n}=-1$ なので単元。16件すべてを除く。

### 残る台の一覧

$1\,183-4-2-16=1\,161$ 件が残る。旗は長さ0から3の順に $1,13,16,6$ 本で計36本。重複度と追跡外の余因子を忘れると旗と追跡台の組は298件。三つの分割因子の台だけを残すと71組。$G,K,M$ ごとの台の数は $16,16,13$。

無限遠の各台とそれに射影される残存割当数を示す。文字列はラベルの集合を表す。

$$
\begin{array}{lr|lr|lr}
\varnothing&705&I&6&L&6\\
AL&49&BI&49&ABIL&4\\
FHJ&188&FHIJLNO&8&ABFHIJLNO&78\\
AFHJLNO&28&BFHIJNO&28&&\\
AFHIJLNO&6&BFHIJLNO&6&&
\end{array}\tag{41}
$$

零における16個の台は次の通り。

$$
\begin{array}{llll}
\varnothing&H&J&O\\
BO&BFJ&FJO&BFJO\\
ABFJ&BFIJNO&AFHIJLN&FHIJLNO\\
ABFHIJLN&AFHIJLNO&BFHIJLNO&ABFHIJLNO
\end{array}\tag{42}
$$

第4節で別扱いにした追跡零ベクトルではどの標点の台も空である。$h_N>0$ と (41)、(42) から (3)、(5) が従う。一の一覧は鏡映による。これらは必要条件であり、実現数の計数や [1] の符号付き巡回順40語の上界の削減を意味しない。定理1の証明を終える。

## 6　高さの狭義上界

ラベルの集合 $S$ に対し $h(S)=\sum_{Y\in S}h_Y$、$\mathcal H=h(\mathcal D)>0$ と書く。下表の最後の行は全六余因子を表す。それぞれの高さにも追跡した評価で (4) を使う。

### 定理2

各行で $h(S)/\mathcal H<p/q$ が成り立つ。鏡映しても成り立つ。残りの列は証明で使う証明書の情報を示す。

$$
\begin{array}{l|c|r|c|rr}
S&p/q&b&\text{contact}&z_1&z_2\\\hline
A&1/3&1&GA&113&108\\
F&3/11&3&GA&42&24\\
H&26/75&2&GA&19&3\\
I&7/27&8&GA&13&2\\
N&7/27&3&GA&27&13\\\hline
ABF&1/2&1&GH&57&25\\
ABFNO&2/3&2&GA&63&40\\
NO&2/5&2&GA&27&9\\
IL&21/47&15&GA&17&0\\
HJ&8/13&1&GH&23&8\\
FHIJL&44/47&1&GA&16&1\\
QZPSWV&9/5&1&GA&29&7
\end{array}\tag{43}
$$

> 特に $h_A+h_B+h_F<\mathcal H/2$、$h_A+h_B+h_F+h_N+h_O<2\mathcal H/3$ である。後者の補集合から $h_H+h_I+h_J+h_L>\mathcal H/3$ も従う。

### 整数証明書

$U(S)=\sum_{Y\in S}u_{GY}$ とし、$u_{GP}$ は $u_{KP}$ に置き換える。両方を追跡しているとき $[CDY]=u_{CY}-u_{DY}$ と書く。後者の曲線上の総和は零。(43) の各行について次を作る。

$$
L_S=b\bigl(pU(\mathcal D)-qU(S)\bigr)+\sum_{C,D,Y}d_{CDY}[CDY].\tag{44}
$$

整数係数の全リストは heights116.py にある。$A$ での補正は零。$ABF$ と $ABFNO$ での補正は順に次の通り。

$$
\begin{gathered}
-[KGB]+[KGH]+[KGI],\\
-2[MGB]+2[MGH]+[MGI]+2[MGL]-2[MGO]+[MGW].
\end{gathered}\tag{45}
$$

残存錐には異なる原始極線が431本あり、41接触で記録する。旗ごとの段差は (14) で復元できる。各行で (44) を全極線に評価するとすべて非負。$z_1$ は零となる極線の数。$z_2$ はそのうち、全極線で値が零となる錐のいずれかに属する異なる極線の数である。

例えば $ABF$ の証明書では57本が零だが、等号が可能な錐に現れるのは25本だけである。この25本ではすべて $u_{GH}=0$。従って $u_{GH}>0$ の場所で寄与は必ず正になる。

$z_2$ 本のすべてで表の接触は零である。同時正値性より等号となる場所はこのような錐に入るか、追跡零ベクトルをもつ。従って大域的な等号は $h_A=0$ または $h_H=0$ を強制し (4) と矛盾する。総和をとれば狭義不等式が従い、定理2を得る。

### 総和の等式だけで残る自由度

431本の極線を辞書順に列として並べる。15ラベルそれぞれで $G,K,M$ の順に最初の追跡標点の行を後の各行から引く。この行列を $B_0^{\rm bal}$、$\mathcal D$ に対する $G$ の九行を $H^{\rm bal}$ とする。厳密な行基本変形で次を得る。

$$
\begin{gathered}
B_0^{\rm bal}\in\mathbb Z^{26\times431},\qquad
\operatorname{rank} B_0^{\rm bal}=13,\qquad
\operatorname{rank}\binom{B_0^{\rm bal}}{H^{\rm bal}}=22.
\end{gathered}\tag{46}
$$

全極線の重みを1とする。rays.tsv のデータ行を1から数え、次の番号の重みを増やす。

$$
J_*=(54,55,56,107,115,126,191,197,198,199,267,275,289).\tag{47}
$$

ファイルの列順は各標点で追跡ラベルを $ABFHIJLNOQZPSWV$ の順に並べたものとする。26本の差のうち各分割因子につき2本、余因子に合計8本を使う。

$J_*$ の部分行列は列フルランク。$B^{\rm bal}_{0,J_*}e=-B_0^{\rm bal}\mathbf1$ の解は13個とも正の有理数で、balance116.log に記録した。先頭は $38602355/712108$。これで全成分正の重みが総和の等式を満たす。各極線の重みをその出現箇所へ等分すれば、全錐で正結合となる。

> (46) より、この線形緩和による分割高さの像は $\mathbb R^9$ の開集合を含む。実際、核の像の次元は $22-13=9$ であり、正の重みが相対内点を与える。これらの組合せが係数曲線に由来することは示していない。

## 7　二つの境界二次超曲面上の四平面

超越次数の仮定を外す。$\mathbb C$ 上で [1, 第7～8節] を用いる。$\mathbf P^{13}$ の座標は $(z,a,b,f,h,i,X,j,\ell,Y,n,o,r,p)$ で $X=I_0$、$Y=L_0$。本節では $z$ は斉次化変数で、$P,Q$ はそれぞれ一、零での値を斉次化したものとする。

$$
\begin{aligned}I_1&=X+i+z,&L_1&=Y+\ell+z,\\ A'&=h-r,& B'&=j+2z-p,\\d&=i+2z,&\lambda&=h-j-z+n-o,\\P&=j+\ell+f-a+z-2o,& Q&=h+i+f-b+2z-2n.\end{aligned}\tag{48}
$$

$\lambda YI_1\ne0$ における閉包の六方程式は次の通り。

$$
\begin{aligned}
 k_1&=2rA'-\lambda\ell,&k_2&=2pB'+\lambda d,\\
 X_1&=r^2Q-\lambda Yz,&X_2&=p^2P+\lambda I_1z,\\
 D_0&=rQX-YZ,&D_1&=pPL_1-I_1S .
\end{aligned}\tag{49}
$$

ここで $Z,S$ はアフィン余因子の評価 $Z_0,S_1$ を二次に斉次化したものである。再現のため、アフィン定数項への代入を示す。

$$
\begin{aligned}
H_0&=rQ,\qquad J_0=pP-j-1,\\
N_0&=-rX,\qquad O_0=pL_1-o-1,\\
F_0&=2O_0-J_0-Y-j\ell+af-a+f+o(P-2).
\end{aligned}\tag{50}
$$

$Z(t),S(t)$ には (7) の傾きを使い、$HI-tBF=LZ$、$JL-AFK=IS$ の二次係数で定数項を定める。これで実現点の外でも多項式が定まる。

### 切断と四つの中心

アフィン座標で $JL+AFK,HI+tBF,JL-AFK,HI-tBF$ を左辺とする恒等式の左辺と右辺の差を順に $U_1,U_2,U_3,U_4$ とする。ここでは第2節のアフィン余因子を使う。次を置く。

$$
\begin{aligned}
E&=HKN-tJO-\lambda IL,&D&=AIO-BLN,\\
R_J&=JD-ABFKN-LOFW,&R_H&=HD+tABFO-INFV .
\end{aligned}\tag{51}
$$

$[t^2]U_2,[t^3]E,[t^5]R_J,[t^5]R_H$ を斉次化したものが四つの二次式 $u,e,v,w$。九三次式は次を斉次化したものである。

$$
\begin{gathered}
 U_1(0),\quad U_2(1),\quad [t^a]U_3,\quad [t^a]U_4\quad (a=0,1),\\
 [t^2]E,\qquad [t^4]R_J,\qquad [t^4]R_H .
\end{gathered}\tag{52}
$$

[2, (52)] の $\Sigma_2,\Sigma_3$ において $z=r=p=i=\ell=f=0$ とし、次の座標を使う。どちらも $y=(3x-4)/(x+3)$ と置く。

$$
\begin{array}{c|rrrrrr}
 &n&o&h&j&a&b\\\hline
\Sigma_2&1&0&0&y&x&-2\\
\Sigma_3&0&1&y&0&-2&x
\end{array}\tag{53}
$$

各 $\chi=\pm2\sqrt{-1}$ について $x=\chi$ と置くと $y=\chi$、自由座標は $X,Y$。それぞれの閉包は次数1の平面である。代入により $P=Q=0$、表の順に $\lambda=\pm(1-\chi)$。(49) の六式、四二次式、九三次式は $X,Y$ に関し恒等的に消える。

### 局所長3の計算

十行に (52) の線形包の一般三次式 $C$ を加える。非消失の検査には $[t^4](R_J+R_H)$ を斉次化した $C_*$ を用いる。(53) への制限は次の通り。

$$
C_*|_{\Sigma_2}=2(x^2+4)/(x+3),\qquad
 C_*|_{\Sigma_3}=-2(x^2+4)/(x+3).\tag{54}
$$

両制限とも二つの $\chi$ で単純に消える。形式的消去に次の順序の十行と十列を使う。$X,Y$ を固定し、残りの横断座標 $s$ は最初の座標系で $o$、次で $n$ とする。

$$
\begin{gathered}
k_1,\ k_2,\ X_1,\ u,\ e,\ v,\ w,\ D_0,\ D_1,\ C,\\
r,\ p,\ z,\ i,\ \ell,\ f,\ h,\ j,\ a,\ b .
\end{gathered}\tag{55}
$$

$X=2,Y=3,C=C_*$ でヤコビ行列の行列式と $s$ による一階微分は次の通り。ヤコビ行列の $s$ 列に負号を付けて右辺とし、解いて微分列を得る。

$$
\begin{array}{c|r|cc}
&\det&r'(0)&p'(0)\\\hline
\Sigma_2&334080+155520\chi&-(4+\chi)/5&0\\
\Sigma_3&-103680+190080\chi&0&2(4+\chi)/15
\end{array}\tag{56}
$$

どちらでも $P'(0)=Q'(0)=-4(4+\chi)/5$。小行列式が非零なので一般の $X,Y,C$ に対し一変数の形式解を得る。

### 残存寄与の取り出し

$X_1=0$ の上で残る式は次を満たす。

$$
X_2=p^2P+(I_1/Y)r^2Q.\tag{57}
$$

四因子 $p,r,P,Q$ は全パラメータで各平面上消えるので、位数3以上は恒等的に成り立つ。(56) と標本の原点での $I_1/Y=2/3$ により三次係数は次の通り。

$$
[s^3]X_2=\begin{cases}
-(128+352\chi)/375&\Sigma_2,\\
-(256+704\chi)/1125&\Sigma_3 .
\end{cases}\tag{58}
$$

いずれも非零であり、パラメータへの有理的依存性から一般の位数はちょうど3である。完備化は長さを保つので、各平面の一般点で十一式は次元11の正則局所環のパラメータ系をなす。四つの二次式を可逆な線形結合で取り直しても、切断順で正則列となる。

(55) の先頭九式で割ると、(56) より完備局所環は $\mathbb C(X,Y)[[s,C]]$ である。(53) と (54) の単純切断から、この環で $\Sigma_i$ は $s=0$ で定まる。従って $p,r\in(s)$ であり、(57) は $s^2g(s,C)$ と書ける。[2, (55)～(56)] の重複度2より $s\nmid g$。(58) から $g(s,0)$ の位数は1である。従って残存サイクルを $C$ で切ると次を得る。

$$
\text{residual weight per plane}=3-2\cdot1=1.\tag{59}
$$

四平面は相異なる。以前の四次元平面と $\Sigma_1$ では $n,o$ がともに零であり、他の二つの二次超曲面はここで (53) により区別される。さらに古い14個の三次元成分では $\lambda=0$。[1, (46)] の平面では一般に $n,o$ とも非零。いずれもここには寄与しない。

## 8　次数とファイバーの上界

[1, 第8節] と同様、規格化開集合に会う成分、およびこれから数える中心の一般点を通る成分を残す。特に四平面を通る残存成分を第一の一般三次切断まで保つ。第7節から各段階でその一般点では固有に交わる。第一の一般三次切断後に [1] の重み12の平面と四つの残存平面を除く。第二の一般三次切断で次を得る。

$$
\begin{aligned}
2(8\cdot117-4)-52-12&=1\,800,\\
3\cdot1\,800-12-4&=5\,384,\\
B=3\cdot5\,384&=\boxed{16\,152}.
\end{aligned}\tag{60}
$$

束の超平面を一つずつ固定する。[1, 第8節] より四二次式による切断後、この超平面内の開部分は次元2以下で、そこにおける三次式系の基底集合は次元0以下である。従って一般の第一三次切断後には次元1以下となる。三次式のパラメータ空間は既約なので、第7節の開条件とも両立する。開集合に会わない曲面を除くと、最後の三次切断の前に超平面は残る各曲面を固有に切る。

### 定理3

(1) だけの下で、規格化されたラベル付き実現集合 $\mathcal X$ と [1, 定理3] の射影に対し次が成り立つ。

$$
\begin{aligned}
\#g^{-1}(\eta),\ \#q^{-1}(\eta)&\le7B/2=56\,532,\\
\#g^{-1}(1),\ \#q^{-1}(1)&\le3B=48\,456,\\
\#\pi_M^{-1}(\xi)&\le B=16\,152,\\
\#\mathcal X<\infty\quad&\Longrightarrow\quad \#\mathcal X\le9B/2=72\,684.
\end{aligned}\tag{61}
$$

### 帰結と再現方法

[1, (54)～(56)] の記法で $I_*$ は実集合のうち複素数上で孤立した点の数、$S_6,S_{<6}$ は実集合に会う曲線を六二次式の一般階数で分けた次数和である。さらに一般三次式で切ると次を得る。

$$
I_*+3(S_6+2S_{<6})\le3B.\tag{62}
$$

接線比の一般の指定値、水準1、有限の場合の実集合に対する評価は順に次の通り。

$$
I_*+\tfrac72(S_6+S_{<6}),\qquad I_*+2(S_6+S_{<6}),\qquad I_*+\tfrac92S_6+6S_{<6}.\tag{63}
$$

これと束の上界により (61) を得る。[1, 第8節] と同じく $F$ 以外に二重根をもつ部分は高々 $10B=161\,520$ 点。元のヤコビ行列の階数15での実弧判定は $s^{48\,457}$ を法として $3B=48\,456$ 次まで行う。定理3の証明を終える。

### 再現方法

展開先で python -B code/replay.py を実行する。割当表・極線・所属表を再生成し、局所代数、整数証明書、正の重み、四つの横断長を検査する。さらに各標点の一覧からの結合、第4節の判定、両二次超曲面の重複度を別途再計算する。

> 16根の場合の排除、規格化実現の存在と有限性、および普遍上界 $\deg\mathcal V\le18$ は未解決である。

### 参考文献

1. Okino, K. (2026). Generative Structural Theory v3.115 — Sixteen Moving Roots for Five Binary Forms of Degree Nine. SD Lab LLC. DOI 10.5281/zenodo.25476455
2. Okino, K. (2026). Generative Structural Theory v3.114 — Two Classes of Stationary Roots for Five Binary Forms of Degree Nine. SD Lab LLC. DOI 10.5281/zenodo.25476445
