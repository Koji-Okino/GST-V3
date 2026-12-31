# Generative Structural Theory v3.100 — Three Fixed Tangent Projections and a Two-by-Two Determinant for Five Binary Forms of Degree Nine

確定版　日本語証明　2026年12月21日

Koji Okino　SD Lab LLC　ORCID 0009-0003-9273-9813

DOI 10.5281/zenodo.25416809

### 要旨

相異なる実九次二元形式五つのうち一つを零形式とし、全体の最大公約式を1とする。十個の三重Vandermonde積の最大公約式の次数が18を超えると仮定する。正規化で固定した三点の各々から有限対一射影を得る。有限の二点では接線比を用いる。無限遠では二つの接線座標がパラメータのアフィン一次式になる。補間行列式の因数分解により超越次数1の必要条件を二行二列の行列式に帰着する。補間対から六次行ベクトルを復元できるための必要十分条件も示す。重根を許す。

### 三つの固定点

第1節の正規化を満たすラベル付き実現の集合を $\mathcal X$ とする。最初の二形式の $t^8$ の係数を $x_8,y_8$ とする。GST v3.99 [4] では入力に応じて二つの傾きから一つを選んだ。今回はどちらも集合全体で使える。

$$
\displaystyle g=\frac{y'(0)}{w'(0)},\qquad q=\frac{x'(1)}{z'(1)},\qquad
 \pi_M=\begin{cases}{[x_8:y_8]}&y_8\ne0,\\{[1:0]}&y_8=0.\end{cases}\tag{1}
$$

**定理1**　$g,q$ の各ファイバーの大きさはそれぞれ $7^{16}$ 以下である。$(x_8,y_8)$ 平面の原点を通る各直線上に写る実現は、逆像をすべて数えても $7^{15}$ 個以下である。従って $(0,0)$ への値の割当ても含め、$\pi_M$ の各ファイバーはこの上界を満たす。

**定理2**　[4] の補間行列 $\Phi$ と(9)の行列 $E$ は $\operatorname{rank}\Phi=15+\operatorname{rank}E$ を満たす。行列式は(13)のように因数分解される。核に属する任意の非零対に対して $\beta(0)\beta(1)\beta(\infty)\ne0$ である。

先に定理2を証明し、第6節で追加の整除判定を与える。実現の存在と $\mathcal X$ 全体の有限性は未解決である。

## 1　正規化と補間

要旨の五形式に対して次を定める。

$$
\mathcal V=\gcd_{i<j<k}\big((F_i-F_j)(F_i-F_k)(F_j-F_k)\big),
 \qquad v=\deg\mathcal V>18.\tag{2}
$$

$\mathcal V$ の根で五つの値はちょうど二種類である。三種類以上あれば非零の三重積が存在し、一種類なら共通零点となる。小さい側のラベルで分割を表す。[1, 第1節] および [4, 第1節] により $v=19$、重複度を含む因子は互いに素で、次数は次の通り。

$$
\begin{array}{c|cc|cccccccccc}
 & A&B&F&G&H&I&J&K&L&M&N&O\\ \hline
 \text{Block}&1&2&12&13&14&15&23&24&25&34&35&45\\
 \text{Degree}&1&1&2&1&2&2&2&1&2&1&2&2
\end{array}\tag{3}
$$

$G,K,M$ の根を $0,1,\infty$ に移す。$M$ を斉次化変数とし、$M=1$ で各有限因子をモニックにする。$A=t-a,B=t-b,G=t,K=t-1$ と置く。モニック二次式 $F,H,I,J,L,N,O$ の $t$ の係数を順に $f,h,i,j,\ell,n,o$ と書く。多項式 $C$ に対し $C_0=C(0), C_1=C(1)$ とする。

第五形式を引き、無限遠で $(0,0,1,1,0)$ となるよう定数倍する。得られる組 $\mathbf F=(x,y,z,w,0)$ が $\mathcal X$ をなす。[4, (4)] から次が成り立つ。

$$
\begin{aligned}
 z&=ABFHKN,&w&=ABFGJO,\\
 x&=w-BHJLN,&y&=z-AHIJO,\\
 HKN-GJO&=\lambda IL,&z-w&=\lambda ABFIL,\\
 D&=n-o,&\lambda&=h-j-1+D\ne0 .
\end{aligned}\tag{4}
$$

### 係数体

$\mathbf F$ の全係数を有理数体に添加した体を $k$ とする。分割の各側の内部差の最大公約式から全因子を $k$ 上で復元できる。[3, 定理1] により $k$ の超越次数は高々1である。$\mathcal V$ は $M$ を含む(3)の積に取る。無限遠の値は指定した斉次次数の係数を指す。

### 核と四つの余因子

各分割因子 $C$ について、ラベル5を含まない側の $\mathbf F$ の一成分を $c_C$ とする。これは $C$ を法として単元である。(5)では十個の対因子だけを使う。斉次次数3と12の対 $(\beta,\alpha)$ を次の剰余の係数に写す行列を $\Phi$ とする。

$$
\Phi:k^{4+13}\longrightarrow k^{17},\qquad
 (\beta,\alpha)\longmapsto\big((\alpha-c_C\beta)\bmod C\big)_C .\tag{5}
$$

$M$ では $\alpha(\infty)-\beta(\infty)$ を取る。列は $\beta,\alpha$ の順でそれぞれ昇べき順とする。行列式では [4, (24)] の行を $F,H,I,K,L,O,G,J,N,M$ の順に並べ替え、各剰余内では昇べき順とする。一行だけの三ブロックのうち順序が逆になる組は $G,K$ だけなので行列式の符号は反転する。二重根でも二次因子は二行を与える。

核の上で $d=\alpha(\infty)=\beta(\infty)$ と置く。$\beta=0$ なら $17>12$ により $\alpha=0$ である。$W_i=\beta F_i-\alpha$ および $\Theta_i=\beta\sum_{j\ne i}F_j-2\alpha$ とする。$\Theta_i$ は [4, (16)〜(20)] の $D_i$ に対応する。同論文の積表示から次を得る。

$$
\begin{aligned}
 W_1&=-uFGHLNO,& W_2&=-v_*FIJKNO,\\
 \Theta_3&=-rFHIKLO,& \Theta_4&=-sFGIJLN .
\end{aligned}\tag{6}
$$

非零側に $i$ が属すればその対因子は $W_i$ を割る。$i$ 以外のちょうど二ラベルが非零側に属すれば $\Theta_i$ を割る。各積は十一次で、四余因子は傾き $d$ のアフィン一次式である。無限遠での係数比較と零、一での評価から次を得る。

$$
\begin{aligned}
 r-s&=2dD,& v_*-u&=d(2+b-a-2D),\\
 r(0)&=C_Gv_*(0),&s(1)&=C_Ku(1),\\
 C_G&=\frac{J_0N_0}{H_0L_0},&C_K&=\frac{H_1O_1}{I_1J_1}.
\end{aligned}\tag{7}
$$

ここまでに必要なのは対合同だけである。導分を使うのは第5節からである。

## 2　単独根での二行二列判定

有限座標で次の積を用いる。

$$
\begin{aligned}
 S&=FIL,&P&=HKO,&Q&=GJN,\\
 U&=P-Q,&V&=tU+2DQ,&T&=2\alpha-\beta(x+y+w).
\end{aligned}\tag{8}
$$

$U$ の次数は高々4で $[t^5]V=\lambda$ となる。核の条件は $SP\mid T$、$Q\mid T-\lambda AB S\beta$、$\alpha(\infty)=\beta(\infty)$ の三つと同値である。実際 $T=-\Theta_3$、$T-\lambda AB S\beta=-\Theta_4$ である。$SP,Q$ の各因子を法とすると対応する三形式の和は $2c_C$ に等しい。この二群は有限の対因子を尽くす。

**命題1**　$\Phi$ の核は次の行列の核と $k$ 上同型である。

$$
E=\begin{pmatrix}U(a)&V(a)\\ U(b)&V(b)\end{pmatrix},\qquad
 \operatorname{rank}\Phi=15+\operatorname{rank}E.\tag{9}
$$

(6)から $T=SP(r_0+dt)$ となる。$-\Theta_3,-\Theta_4$ の表示を引き $S$ を消去する。(7)から次を得る。

$$
\lambda AB\beta=(r_0+dt)P-(r_0+dt-2dD)Q=r_0U+dV .\tag{10}
$$

$a,b$ での評価から $E(r_0,d)^{\mathsf T}=0$ を得る。逆にこの核の任意のベクトルを取る。$a\ne b$ なので次の分子は $AB$ で割り切れる。

$$
\beta=\frac{r_0U+dV}{\lambda AB},\qquad
 \alpha=\frac{\beta(x+y+w)+SP(r_0+dt)}2 .\tag{11}
$$

次数は高々3と12で、指定次数の係数はいずれも $d$ である。(10)から有限の二整除条件が成立する。二構成は互いに逆な線形写像なので、階数と核次元の関係から(9)を得る。

### 定数因子を含む行列式

モニック多項式の順序付き列 $\mathcal L=(C_i)$ に対し次を定める。

$$
\mathfrak c(\mathcal L)=\prod_{i<j}\operatorname{Res}(C_j,C_i),\quad
 \mathcal L_1=(F,H,I,K,L,O),\quad \mathcal L_2=(G,J,N).\tag{12}
$$

$\operatorname{Res}(C_j,C_i)$ は $C_j$ の根での $C_i$ の値を重複度込みで掛けた積である。昇べき基底で同時剰余写像の行列式は $\mathfrak c$ となる。各ブロック $j$ ごとに $0\le k<\deg C_j$ に対するモニック基底 $(\prod_{i<j} C_i)t^k$ を用いる。基底変換の行列式は1で、ブロック三角行列の対角ブロックは $C_j$ を法とする乗算である。各根の局所変数のべきで見ると乗算行列は三角形なので、その行列式は重複度込みの値の積になる。

第1節の行順で次の等式が成り立つ。

$$
\boxed{\displaystyle \det\Phi=
 \frac{\lambda^3\,\mathfrak c(\mathcal L_1)\mathfrak c(\mathcal L_2)
 \operatorname{Res}(Q,S)}{16(b-a)}\det E .}\tag{13}
$$

入力を $(\beta,\alpha)$ から $(\beta,T)$ に変える写像の行列式は $2^{13}$ である。$T_{12}=[t^{12}]T$、$d=[t^3]\beta$ とすると無限遠での $(T_{12}-d)/2$ を含む17行からそれぞれ $1/2$ が出る。$T=T_{<11}+SP(r_0+r_1t)$ と書く。モニック除算の行列式は1。剰余の11列と三次式の4列の交換は偶置換である。最初の11行から $\mathfrak c(\mathcal L_1)$ が出る。$\beta_j=[t^j]\beta$ とすると、残る六列の順は $(\beta_0,\beta_1,\beta_2,d,r_0,r_1)$ で、最終行は $r_1-d$ を与える。第6列を第4列に加え、右下の成分 $+1$ で余因子展開すると、符号を変えずに $r_1=d$ と置ける。

$Q$ を法とする $S$ の乗算に続いて $\mathcal L_2$ の同時剰余を取ると、行列式から $\operatorname{Res}(Q,S)\mathfrak c(\mathcal L_2)$ が出る。残る五列は昇べき係数で次の通りである。

$$
-\lambda AB,\quad -\lambda tAB,\quad -\lambda t^2AB,\quad
 V-\lambda t^3AB,\quad U .\tag{14}
$$

第4列には $tP-\lambda t^3AB=(V-\lambda t^3AB)+(t-2D)Q$ を使う。(8)により右辺第1項の次数は高々4なので、これが剰余である。第5列は $P\bmod Q=U$ である。行列式1の基底 $(AB,tAB,t^2AB,1,t)$ に移す。最後の二列は $AB$ を法として順に $V,U$ となる。$a,b$ での評価の行列式は $b-a$ であり、最後の小行列式は $-\det E/(b-a)$ となる。この負号は $(-\lambda)^3$ の負号と相殺する。2のべきは $2^{13-17}=1/16$ となり、(13)を得る。

## 3　零と一での非消失

非零核要素で $\beta(0)=0$ と仮定する。(5)により $\alpha(0)=0$ でもある。両形式を $G$ で割り、残るすべての対合同を満たす次数2と11の対 $(B_2,A_{11})$ を得る。ラベルの部分集合 $S_*$ に対し $\widehat W_{S_*}=B_2\sum_{i\in S_*}F_i-A_{11}$ とする。選んだラベルのうちちょうど一つが非零側なら、対応する残りの対因子はこの式を割る。(3)から定数 $m_2,v_2$ が存在して次を満たす。

$$
\widehat W_{24}=m_2 FHJLMO,\qquad \widehat W_2=-v_2 FIJKNO .\tag{15}
$$

両積の斉次次数は11である。差を取り、$M=1$ に戻して $FJO$ を消去する。$\beta(1)=0$ の場合は $K$ で割り、$\widehat W_{13}=m_1 FHIJMN$ と $\widehat W_1=-v_1 FGHLNO$ を使う。差を取り $FHN$ を消去する。それぞれ次式となる。

$$
\begin{aligned}
 B_2 ABG&=m_2 HL+v_2 IKN,\\
 B_2 ABK&=m_1 IJ+v_1 GLO .
\end{aligned}\tag{16}
$$

いずれの場合も $B_2\ne0$ なので二定数は同時には零にならない。$a,b$ では右辺の全因子が単元だから両定数は非零で、比は最初の場合 $-IKN/(HL)$、二番目の場合 $-GLO/(IJ)$ に両点で一致する必要がある。(17)の $a,b$ の行は、それぞれの点で二つの比に共通する符号を示す。

$$
\begin{array}{c|rrrrrr}
 &\mathrm{AGKB}&\mathrm{BAGK}&\mathrm{GKBA}&\mathrm{ABGK}&\mathrm{BGKA}&\mathrm{GKAB}\\ \hline
 a&+&-&-&-&+&-\\
 b&-&+&+&+&-&+\\
 C_G&+&+&-&+&-&-\\
 C_K&+&-&+&-&-&+\\
 \text{Orders}&54&10&10&2&2&2
\end{array}\tag{17}
$$

[4] の80語を $M$ で切り、大小文字を無視し $G$ が $K$ に先行する向きにする。モニック二次式は右側にある自分の記号が奇数個のときだけ負であり、二重根による符号変化はない。code/catalogue.py と code/fixed_marks.py で両方向から数える。$a,b$ の符号は常に逆なので両方の消失が排除される。

## 4　無限遠での非消失

今度は非零核要素で $d=0$ と仮定する。(7)より $r=s$、$u=v_*$ は定数で、(10)より最初の定数は非零である。定数倍して次のように取る。

$$
r=s=1,\qquad u=v_*=c\ne0,\qquad C_G=C_K=1/c .\tag{18}
$$

(17)で同符号はAGKBとBGKAだけである。まずBGKAを除く。恒等式 $\Theta_3-W_1-W_2=\beta w$ と $\Theta_4-W_1-W_2=\beta z$ を整理する。

$$
\begin{aligned}
 \beta ABGJ&=-HKIL+c(GHL+IJK)N,\\
 \beta ABHK&=-GJIL+c(GHL+IJK)O .
\end{aligned}\tag{19}
$$

第1式に $HK$、第2式に $GJ$ を掛け、差に(4)を用いる。得られた式の $t^5$ の係数を比較する。

$$
\begin{aligned}
 (HK)^2-(GJ)^2&=\lambda c(GHL+IJK),\\
 h-j-1&=\lambda c,\qquad D=\lambda(1-c).
\end{aligned}\tag{20}
$$

各単独根で(10)から $HKO=GJN$ である。(4)の第3行の左の式に $O$ を掛け、これを用いる。

$$
\lambda ILO=GJ(N-O)(N+O)\qquad(t=a,b).\tag{21}
$$

### BGKA配置

この場合 $b<0<1<a$、$c<0$、$I_0L_0>0$ で、$a,b$ の両点で $IL<0$ となる。80語すべてで $F,H,J,N,O$ は四つの点で正である。これらは(17)と同じ数え方で得られる。零で(4)は $-H_0N_0=\lambda I_0L_0$ となるので $\lambda<0$。(21)から $(N-O)(a)>0>(N-O)(b)$ を得る。$N-O$ は傾き $D$ の一次以下の式だから $D>0$ となり(20)に反する。

### AGKB配置のモニック二次式

ここでは $a<0<1<b$、$c>0$ であり、七つの二次式は四つの点で正である。(20)から次の多項式はモニック二次式となる。

$$
P_*=\frac{HK-GJ}{\lambda c},\qquad P_*(HK+GJ)=GHL+IJK .\tag{22}
$$

整理すると $H(KP_*-GL)=J(KI-GP_*)$ となる。括弧内の差は高々二次であり、$H,J$ は互いに素なので共通の定数 $m$ について次が成立する。

$$
KI-GP_*=mH,\qquad KP_*-GL=mJ,\qquad i+\ell=2[t]P_* .\tag{23}
$$

最後の等式は二次の係数を比較したものである。零で $-I_0=mH_0$ だから $m\ne0$。$p=\lambda m,\ q_*=cp$ とし、$j=0,1$ で $P_{*j}=P_*(j)$ と書く。(23)、(4)、(22)の端点評価から次を得る。

$$
\begin{aligned}
 H_0&=-I_0/m,&J_0&=-P_{*0}/m,&N_0&=pL_0,&I_0&=q_*P_{*0},\\
 J_1&=-L_1/m,&H_1&=-P_{*1}/m,&O_1&=pI_1,&L_1&=q_*P_{*1}.
\end{aligned}\tag{24}
$$

### 二つの一次以下の商

$H$ を法として $KI=GP_*$ および $\lambda cP_*=-GJ$ であり、(4)より $cP_*O=IL$。$J$ を法として $KP_*=GL$、$cP_*N=IL$ となる。(22)より $P_*$ は $HJ$ と互いに素なので消去できる。よって $H\mid cKO-GL$ および $J\mid cGN-KI$ である。両商の傾きは $c-1$ であり、$c=1$ なら定数になる。(24)により最初の商を一、次の商を零で評価する。

$$
\frac{cKO-GL}{H}=(c-1)K+mq_*,\qquad
 \frac{cGN-KI}{J}=(c-1)G-mq_* .\tag{25}
$$

反対側の端点で評価すると共通の正の比を得る。

$$
\sigma=\frac{cO_0}{I_0}=\frac{cN_1}{L_1}=q_*+\frac{1-c}{m}>0 .\tag{26}
$$

### 反射対称性への帰着

$\Delta_0=x-y$ とする。同一の正規化による [1, (5)〜(7)] の恒等式を使う。

$$
\begin{aligned}
 \Delta_0-w&=FHLO(\omega-t),& \omega&=a^2I_0/L_0^2,\\
 \Delta_0+z&=FIJN(t-1+\zeta),& \zeta&=(b-1)^2L_1/I_1^2,\\
 GK&\mid AIO+BLN,& \omega-\zeta&=2a+2b+i+\ell .
\end{aligned}\tag{27}
$$

$2W_1-\Theta_3=\beta(\Delta_0-w)$ と $\Theta_4-2W_2=\beta(\Delta_0+z)$ に(6)と(18)を使い、(27)の共通積を消去する。得られる式とその端点での帰結は次の通りである。

$$
\begin{aligned}
 \beta(\omega-t)&=KI-2cGN,& \beta(t-1+\zeta)&=2cKO-GL,\\
 \beta(0)&=-I_0/\omega,& \beta(1)&=-L_1/\zeta,\\
 \zeta-1&=2\sigma\omega,& \omega-1&=2\sigma\zeta .
\end{aligned}\tag{28}
$$

最後の二式の差から $(1+2\sigma)(\omega-\zeta)=0$ である。$\sigma,\omega,\zeta>0$ だから $\omega=\zeta=1/(1-2\sigma)>1$ となる。(27)の $GK$ による整除と(24)から次の第1行を得る。(28)に代入し $q_*=cp$ を使う。

$$
\begin{aligned}
 O_0&=-abp/\omega,&N_1&=(1-a)(b-1)p/\zeta,\\
 P_{*0}&=-2ab/(\omega-1),& P_{*1}&=2(1-a)(b-1)/(\omega-1).
\end{aligned}\tag{29}
$$

(29)より $P_{*1}-P_{*0}=2(a+b-1)/(\omega-1)$ である。モニック性により $[t]P_*=P_{*1}-P_{*0}-1$ なので、(23)と(27)に代入して次を得る。

$$
0=2a+2b+i+\ell=2(a+b-1)\frac{\omega+1}{\omega-1} .\tag{30}
$$

従って $a+b=1$、$P_{*0}=P_{*1}$ である。よって $i+\ell=-2$、$I_0=L_1$ となる。モニック二次式 $L(t)$ と $I(1-t)$ は一次の係数と$t=1$ での値が等しいので一致する。これは [2, 定理2] に反する。従って $d\ne0$ であり定理2が従う。

## 5　三つの接線射影

$\delta:k\to k$ を非零の $\mathbb Q$ 導分とし、$t$ を固定する。[4, 第3節] より、次の六次行ベクトルから $\ker\Phi$ の非零対を得る。$\mathbf F$ のべきは成分ごとに取る。(31)と(41)の $\mathbf Y$ は任意の五成分列である。

$$
\begin{aligned}
 \mathcal V\mathcal R\cdot\mathbf Y&=\det(\mathbf1,\mathbf F,\mathbf F',\delta\mathbf F,\mathbf Y),\\
 \beta&=\frac{\mathcal R\cdot\mathbf F^2}{AB\mathcal V},\qquad
 \alpha=\frac{2\mathcal R\cdot\mathbf F^3}{3AB\mathcal V}.
\end{aligned}\tag{31}
$$

$G,K,M$ での局所変数 $\rho$ を順に $t,t-1,1/t$ とする。無限遠では $\widetilde{\mathbf F}=\rho^9\mathbf F(1/\rho)$ と因子の対応する斉次表示を用いる。$e$ を非零側の指示ベクトル、$\gamma$ をその固定点での共通の非零値として、各座標で次のように書く。

$$
\mathbf F=\gamma e+\rho T_*+O(\rho^2),\qquad \mathcal V=\rho V_*,\qquad V_*(0)\ne0.\tag{32}
$$

無限遠では $\widetilde{\mathbf F}$ の微分列から $\widetilde{\mathbf F}$ の倍数を除くと $-\rho^7\mathbf F'(1/\rho)$ が残る。この座標で(31)を適用した行は $-\rho^6\mathcal R(1/\rho)$、三次式は $-\rho^3\beta(1/\rho)$ なので、固定点での値は $-\beta(\infty)$ である。

各座標で $\delta\rho=0$ である。(31)の第4列から $(\delta\gamma/\gamma)\mathbf F$ を引いて $\rho$ で割ると、固定点で $T_*$ の倍数は行列式に寄与しない。従ってその点での行の作用は $\gamma\det(\mathbf1,e,T_*,\delta T_*,\mathbf Y)/V_*(0)$ で与えられる。[4, (9)] より $\rho^2\mid\mathcal R\cdot e$ だから、二次モーメントの一次項に寄与するのは $2\gamma\rho(e\odot T_*)$ の項である。$AB\mathcal V$ で割ると局所三次式の値は次となる。

$$
\frac{2\gamma^2}{A(0)B(0)V_*(0)^2}
 \det(\mathbf1,e,T_*,\delta T_*,e\odot T_*) .\tag{33}
$$

$A(0),B(0)$ は局所座標での値、$\odot$ は成分ごとの積である。非零側のラベルを $s_1<s_2$、残りのうち5以外のラベルを $k_1<k_2$ とする。$G,K,M$ に対し $(k_1,k_2)$ は順に $(2,4),(1,3),(1,2)$ である。(33)の行列式は次に等しい。

$$
\epsilon_C(T_{*s_2}-T_{*s_1})(T_{*k_1}\delta T_{*k_2}-T_{*k_2}\delta T_{*k_1}),
 \quad(\epsilon_G,\epsilon_K,\epsilon_M)=(-1,-1,1).\tag{34}
$$

定理2により三つの行列式はすべて非零である。従って $\delta g,\delta q$ は非零である。無限遠での補集合の二成分は $x_8,y_8$ である。どちらかが零ならその $\delta$ による像も零となるので両方とも非零である。特に $\delta(x_8/y_8)\ne0$ である。ここでの結論は非零導分を持つ点についてのものである。

### 三種類のファイバーの評価

(4)の $w,z$ の積表示より $w'(0),z'(1)$ は非零である。$\eta\in\mathbb R$ を固定する。$g=\eta$ のとき $k$ が $\mathbb Q(\eta)$ 上超越的なら、超越基底による偏微分は分離性により $g$ を零にする $k$ の非零導分に延長できる。これは(33)〜(34)に反する。$q$ と、定義される場合の $x_8/y_8$ も同様である。$y_8=0$ なら直接 $k$ は有理数体上代数的となる。

従って次の各方程式が $\mathcal X$ 内で定める集合は可算である。最後の二式では共通零点も含む。[4, 第4節] により各集合は半代数的なので [3, 第5節] から有限である。

$$
g=\eta,\qquad q=\eta,\qquad x_8-\eta y_8=0,\qquad y_8=0 .\tag{35}
$$

[4, (25)〜(27)] の開条件付き表示は16変数で四次以下の18等式を使う。[4, 第4節] の補題により、開集合内で $\nu$ 変数、次数 $d_0$ 以下の等式の共通零点が有限なら、その個数は $(2d_0-1)^\nu$ 以下である。零で $y=AH\,Y_G$、$Y_G=BFKN-IJO$ と書き、一で $x=BJ\,X_K$、$X_K=AFGO-HLN$ と書く。$Y_G(0)=X_K(1)=0$ より約分して次を得る。

$$
g=\frac{H_0Y_G'(0)}{B_0F_0J_0O_0},\qquad
 q=\frac{J_1X_K'(1)}{A_1F_1H_1N_1} .\tag{36}
$$

分子中の各導関数は $G,K$ が固定されているためパラメータ次数が高々3である。従ってどちらの傾きも分母を払った等式は高々四次であり次を得る。

$$
\#g^{-1}(\eta),\ \#q^{-1}(\eta)\ \le 7^{16}=33\,232\,930\,569\,601 .\tag{37}
$$

### 小さい整数係数の一次式の束

(4)の八次係数を取ると次となる。

$$
x_8=f-a-h-\ell-D,\qquad y_8=f-b-1-i-j+D .\tag{38}
$$

(35)の第3式では係数 $-1$ の $a$ を、第4式では係数 $-1$ の $b$ を消去する。どちらも15変数で四次以下を保つ。これで定理1が従う。

$$
\#\pi_M^{-1}(\xi)\le 7^{15}=4\,747\,561\,509\,943\qquad(\xi\in\mathbf P^1(\mathbb R)).\tag{39}
$$

実数一つで記録するには有限の傾き $s_*$ を $s_* /(1+|s_*|)$ に、無限方向を1に送る。この単射は上界を保つ。

## 6　六次行ベクトルの厳密判定

両単独因子を含む全分割因子 $C$ に対し、$e_C$ をラベル5を含まない側の指示ベクトルとする。斉次六次式の行 $\mathcal R$ が次の条件を満たすとき許容行と呼ぶ。

$$
\mathcal R\cdot\mathbf1=\mathcal R\cdot\mathbf F=\mathcal R\cdot\mathbf F'=0,\qquad
 C^2\mid\mathcal R\cdot e_C\quad\text{for every }C .\tag{40}
$$

$(\beta,\alpha)\in\ker\Phi$ とする。次の行列式と行を定める。

$$
\begin{aligned}
 \Delta&=\det(\mathbf1,\mathbf F,\mathbf F',\mathbf F^2,\mathbf F^3),\\
 C_*&=\tfrac32\alpha\mathbf F^2-\beta\mathbf F^3,\\
 \mathcal B\cdot\mathbf Y&=\det(\mathbf1,\mathbf F,\mathbf F',C_*,\mathbf Y).
\end{aligned}\tag{41}
$$

$\Delta$ は非零である。零なら $\mathbf F$ の零乗から三乗までの独立な四列の $k(t)$ 上の張る空間に $\mathbf F'$ が入る。$F_5=0$ より補間三次式の定数項は零であり、[3, 第4節] の留数計算が適用できる。局所的な一次係数の留数和は分割点で19以上、その他の点の合計で $-1$ 以上となる。従って総和は18以上だが、無限遠の座標反転により総和はちょうど9となり矛盾する。

第5節と同様、座標反転で重複列を除くと微分列は次数7を寄与する。従って $\Delta$ の斉次次数は $9+7+18+27=61$、$\mathcal B$ は $9+7+30=46$ である。反転で両行列式に生じる負号は行を与える商で相殺される。

**命題2**　(42)の商は順に斉次次数2および8の多項式である。(31)の二つのモーメントを持つ許容行が存在するための必要十分条件は $\mathcal Q$ が $\mathcal N$ の全成分を割ることである。この行は一意である。

$$
\mathcal Q=\frac{\Delta}{AB\mathcal V^3},\qquad
 \mathcal N=\frac{\mathcal B}{\mathcal V^2},\qquad
 \mathcal R=\frac{\mathcal N}{\mathcal Q}\quad\text{when divisible}.\tag{42}
$$

多項式性を示すため各根で重複度を含む分割因子 $C$ を取る。第1節で選んだ成分を使い $\mathbf F=c_C e_C+C U_*$ と書く。$\mathbf F'$ から $(c_C'/c_C)\mathbf F$ を引くと、得られる列は $C$ を法として $C'U_*$ となる。逆数座標でも同様である。

### 重複度を保った整除

二つのべきの列から $\mathbf F$ の倍数を除き、それぞれ $C$ で割る。得られる列は $C$ を法として次を満たす。

$$
\begin{aligned}
 U_2&=(\mathbf F^2-c_C\mathbf F)/C\equiv2c_C(e_C\odot U_*)-c_C U_*,\\
 U_3&=(\mathbf F^3-c_C^2\mathbf F)/C\equiv3c_C^2(e_C\odot U_*)-c_C^2U_*,\\
 U_3-\tfrac32c_C U_2&\equiv\tfrac12c_C^2U_* .
\end{aligned}\tag{43}
$$

整理した微分列とこの二列は $C$ を法として二つのベクトルで生成される部分加群に入る。従って外積は $C$ で割り切れる。単独分割では非零側の唯一の成分が $c_C$ 自身なので $e_C\odot U_*=0$ である。従って三列が $C$ を法として一ベクトルの倍数になり、外積は $C^2$ を含む。除いた二因子を戻すと対分割で $C^3\mid\Delta$、単独分割で $C^4\mid\Delta$ である。

$\mathcal B$ の第4列を整理して $C$ で割ると $\tfrac32\alpha U_2-\beta U_3$ となる。対合同により、また単独分割では直接に、これは $C$ を法として $U_*$ の倍数である。よって $C^2\mid\mathcal B$ である。$61-2-3\cdot19=2$、$46-2\cdot19=8$ より(42)の多項式性が従う。

### 行の復元

(41)の基底五列を代入すれば $k(t)$ 上の行は一意に決まる。特に次を得る。

$$
\mathcal B\cdot\mathbf F^2=\beta\Delta,\qquad
 \mathcal B\cdot\mathbf F^3=\tfrac32\alpha\Delta .\tag{44}
$$

従って指定モーメントから(42)が必要である。逆に整除できれば行は最初の三列を消し、二つのモーメントを持つ。$3c_C\mathbf F^2-2\mathbf F^3$ を $C^2$ を法として展開する。$e_C\odot e_C=e_C$ なので $C$ の一次項が相殺される。

$$
c_C^3\mathcal R\cdot e_C\equiv
 \mathcal R\cdot(3c_C\mathbf F^2-2\mathbf F^3)
 =3AB\mathcal V(c_C\beta-\alpha)\equiv0\pmod{C^2} .\tag{45}
$$

最後は単独分割で $C\mid AB$、対分割で(5)を用いた。$c_C$ は単元なので、$\mathcal Q$ と分割因子が根を共有する場合も(40)が従う。

### 代数性の判定と限界

$\det E\ne0$ なら(9)と(31)により正規化係数はすべて有理数体上代数的である。$\det E=0$ のとき、定理2より $E$ の第1列は非零である。零なら $(1,0)$ が $d=0$ の非零核要素を与えるからである。よって $\beta(\infty)=1$ の対は一意で、(11)で $d=1$ および次の値を使えばよい。

$$
r_0=-V(\tau)/U(\tau),\qquad \tau\in\{a,b\},\quad U(\tau)\ne0 .\tag{46}
$$

**必要条件**　$\operatorname{trdeg}_{\mathbb Q} k=1$ なら $\operatorname{rank}E=1$ で、(46)から計算した全五成分について $\mathcal Q\mid\mathcal N_i$ である。一つでも整除に失敗すれば代数性が従う。合格すれば許容行が得られる。非零導分から来るかどうかはさらに検討を要する。

各整除は非零二次形式に掛ける斉次六次形式を未知とする線形系で検査できる。これで無限遠の根も扱える。各成分に二つのスカラー条件が残るが、その独立性は主張しない。

### 計算の範囲

code/compress.py の五つの人工例では階数対 $(17,2)$ が二件、$(16,1)$ が二件、$(15,0)$ が一件であり、各例で元の行列から(14)の全五列を取り出し、符号を含む行列式の公式を検査する。特異な三例では核の基底ベクトル計四本を(11)で復元する。最後の例は $\mathcal X$ 上では不可能である。どの例も実現例とは主張しない。候補は従来と同じ80語・22同値類である。

### 参考文献

1. Okino, K. (2026). Generative Structural Theory v3.96 — Reconstructing Five Binary Forms of Degree Nine from Five Real Parameters. SD Lab LLC. DOI 10.5281/zenodo.25416740

2. Okino, K. (2026). Generative Structural Theory v3.97 — A Finite-to-One Projection to the Real Projective Plane for Five Binary Forms of Degree Nine. SD Lab LLC. DOI 10.5281/zenodo.25416757

3. Okino, K. (2026). Generative Structural Theory v3.98 — A Finite-to-One Projection to the Real Projective Line for Five Binary Forms of Degree Nine. SD Lab LLC. DOI 10.5281/zenodo.25416775

4. Okino, K. (2026). Generative Structural Theory v3.99 — Tangent Ratios and an Explicit Integer Projection for Five Binary Forms of Degree Nine. SD Lab LLC. DOI 10.5281/zenodo.25416790

