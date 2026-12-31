# GST v3.139　三次式による復元と九次五形式の端点値の上界

確定版　2026年12月25日　DOI 10.5281/zenodo.25583365

沖野 浩二（SD Lab LLC）

数式・定理・文献の番号は英文と共通である。実配置の議論は第1、2節、複素倍率ファイバーの議論は第3節以降に記す。

## 1　五つの実標点

零形式を含み、最大公約数が1の相異なる実二元九次形式 $F_1,\ldots,F_5$ を考える。実配置については次を仮定する。

$$
\deg\gcd_{i<j<k}\big((F_i-F_j)(F_i-F_k)(F_j-F_k)\big)>18.\tag{1}
$$

[4, 定理1] により代表語を $\mathtt{AGkbM}$ とし、$G,K,M$ を順に $\infty,0,1$ に置く。有限順序は $\mathtt{kbMa}$ で、$B=X-b$, $A=X-a$, $0<b<1<a$ と書く。全形式から $F_5$ を引き、$G$ での先頭係数のブロック差で割る。以下で数える対象はこのラベル付き規格化差である。

**定理1**　位置 $a$ とモニック二次因子 $F,J$ を固定すると、規格化実配置は高々3個である。次数3以下の一つの多項式の許容根ごとに配置が高々1個定まる。

### 五つの一次残余式

$K=X$, $M=X-1$ とし、$C=F,H,I,J,L,N,O$ について $C=X^2-s_C X+p_C$ と置く。[4] よりすべて $4p_C>s_C^2$ を満たす。根の積 $p_C$ を順に $f,h,i,j,l,n,o$ と略記する。因子の積では大文字は多項式を表す。各実標点で形式は二つの値を取る。符号付き順序の大文字は $c_9$ で割る前に小ブロックの値が大きいこと、小文字はその逆を表す。小ブロックと次数は次のとおりである。

$$
\begin{array}{c|cccccccccccc}C&A&B&F&G&H&I&J&K&L&M&N&O\\\hline B_C&1&2&12&13&14&15&23&24&25&34&35&45\\ \deg C&1&1&2&1&2&2&2&1&2&1&2&2\end{array}\tag{2}
$$

$G$ で小ブロックから大ブロックを引いた先頭差を $c_9<0$ とし、$P_i=(F_i-F_5)/c_9$ と置く。成分和が零の $v$ に対し $P_v=\sum v_iP_i$ と書く。[4, (4)～(7)] の165本の原始整数行を0始まりの辞書順に使う。成分は $-2$ から $2$、最初の非零成分は正である。ブロック和が零の有限因子は $P_v$ を割る。行 $0,2,3,12,80$ から次式を得る。

$$
\begin{gathered}
P_4=d ABFJO,\qquad P_3-P_4=ABFILM,\qquad P_3=ABFHKN,\\
P_2=P_3-AHIJO,\qquad P_1=P_4+BHJLN .
\end{gathered}\tag{3}
$$

九次の係数は $v_1+v_3$ である。行0は八次で、$K$ での評価から $d>0$ となる。$ABF$ を消去して係数を比べる。

$$
XHN-dJO=MIL,\qquad d=1+s_I+s_L-s_H-s_N.\tag{4}
$$

次の五行は $P_v=cD(X-t)$ の形である。符号欄は各標点での $P_v/D$ の符号を表す。ブロック和に $c_9$ で割った後の標点の符号を掛け、右にある不可視の実根ごとに符号を反転する。

$$
\begin{array}{c|rcl|l}
 &c&D&t&\text{signs}\\\hline
11&-1&AJKNO&\lambda&B-\\
13&-1&AJLMO&\mu&B+\\
59&1&FHLO&\rho&B-,\ M+\\
65&2&FIJN&\sigma&M-,\ A+\\
84&2&BHIMN&\tau&K-,\ A+
\end{array}\tag{5}
$$

例えば行59は $v=(1,-1,0,-1,1)$ であり、有限不可視積 $FHLO$ は実軸上のすべての点で正である。

### 七つの根の積の決定

(4) を使い、(3) と (5) で $X^8$ の係数を比べる。

$$
\begin{aligned}
\lambda&=2s_H-s_L-1,&\mu&=2s_I-s_N,\\
\rho&=s_I+2s_J-2s_F,\\
2\sigma&=a+b-2s_F+3s_H-2s_I-1+s_O,\\
2\tau&=a+s_F-2s_I+s_J+s_L-2 .
\end{aligned}\tag{6}
$$

$$
\lambda<b<\mu,\qquad b<\rho<1<\sigma<a,\qquad 0<\tau<a.\tag{7}
$$

(7) は (5) の最終列と係数 $c$ の符号から従う。零での四つの差は $(0,V,0,V)$、$V=abd fjo>0$ である。行 $13,59,65,84$ は $2V,-2V,-V,-V$ を取る。これらを代入し、正の因子を消去する。

$$
\begin{gathered}
 il=djo,\qquad hi=bdf,\qquad adfo=hln,\qquad \mu l=2bdf,\\
 \rho hl=2abd j,\qquad 2\sigma in=abd o,\qquad 2\tau hin=adfjo .
\end{gathered}\tag{8}
$$

従って $jl=2\tau i$ および $n=aio/(bl)$ である。代入すると $hj=\mu\tau$, $bh^2=\mu\sigma f$, $\rho h^2 f=a\mu^2\tau$ を得る。特に次が成立する。

$$
\boxed{\rho\tau f=a j^2},\qquad jl=2\tau i .\tag{9}
$$

正の積に関する解はすべて次の形になる。

$$
\begin{gathered}
 f^2=\frac{ab\mu\tau}{\rho\sigma},\quad h^2=\frac{\mu\sigma f}{b},\quad
 i=\frac{bdf}{h},\quad l=\frac{2bdf}{\mu},\\
 j=\frac{\mu\tau}{h},\quad o=\frac{2ab^3d}{\mu\rho\sigma},\qquad
 n=\frac{aio}{bl}.
\end{gathered}\tag{10}
$$

平方根は正のものを取る。(7) より $b<\rho\sigma<a$ および $\mu\rho\sigma>b^2$ となる。これらの順序条件と $hj=\mu\tau$ を (10) に用いると、(11) の左側の連鎖不等式と $o$ の上界が従う。$o$ の下界は $O$ の判別式が負であることから従う。

$$
b<\frac{f^2}{hj}=\frac{ab}{\rho\sigma}<a,\qquad \frac{s_O^2}{4}<o<2abd.\tag{11}
$$

## 2　一つの位置と二因子からの復元

**定理1の証明**　行84と行75に (3) を代入して共通因子を消去する。

$$
\begin{aligned}
 JL+XAF&=2IM(X-\tau),\\
 JL-XAF&=O(\alpha X+c),\qquad \alpha=a+s_F-s_J-s_L,\quad c=jl/o .
\end{aligned}\tag{12}
$$

実際、この二行は $P_1+P_3-P_4$ と $P_1-P_3-P_4$ である。後者は $BHN(JL-XAF)$ に等しく、$O$ で割り切れる。$\gcd(O,BHN)=1$ なので $O$ は $JL-XAF$ を割る。この差では四次項が消え、定数項は正となる。第一式を $X=1$ で評価すると $J(1)L(1)=(a-1)F(1)$ となる。

$a,F,J$ を固定する。次の四定数を定め、$\tau$ の候補を $T$ と書く。

$$
\begin{gathered}
R=aj^2/f,\qquad C=2(s_F-s_J),\qquad D=2-a-s_F+2C-s_J,\\
e=(a-1)F(1)/J(1)-1+D .
\end{gathered}\tag{13}
$$

(6)、(9) と1での評価により $I,L$ の係数は次のように決まる。

$$
\begin{aligned}
s_I&=C+R/T,& s_L&=2T+D+2R/T,\\
l&=2T+e+2R/T,& i&=jl/(2T).
\end{aligned}\tag{14}
$$

この代入後、(12) の第一式の左辺から右辺を引き $T^2$ を掛けると $X(X-1)P(T)$ となる。ここで

$$
\begin{aligned}
P(T)={}&2(s_J-C)T^3+(e-j+s_J D+f+a s_F-2C-2R)T^2\\
       &+(2s_JR-je)T-2jR .
\end{aligned}\tag{15}
$$

実際、$X^4,X^3$ の係数は消え、差は0と1で零になる。$X^2$ の係数を取ると (15) を得る。$P(0)=-2jR<0$ なので恒等零にはならない。区間 $(0,a)$ の候補は高々3個で、$3s_J\le2s_F$ のときは高々2個である。等号なら次数が下がり、狭義不等号なら三次係数が負で少なくとも一つ負根がある。

### 残る実位置を定める正の行列式

候補から得た $I,L$ の判別式がともに負なら、$JL-XAF$ を調べる。次数は高々3、定数項は $jl>0$ であるから、実数上モニックな既約二次因子は高々一つである。(12) によりその因子が存在し、$O$ に一致する必要がある。$\alpha=0$ の場合も含む。これで $d=il/(jo)$ が決まる。

行13は $P_2-P_3+P_4=-AJLMO(X-\mu)$ を表す。$-AJO$ を消去する。

$$
HI=d(X-b)F+LM(X-\mu).\tag{16}
$$

$I$ を法とする剰余の基底を $1,X$ とする。$U=[dF]_I$, $W=[LM]_I$, $V=U+W=p+qX$ と置く。$b,\mu$ に関する連立系は

$$
bU+\mu W=[XV]_I .\tag{17}
$$

因子の互いに素性より $W\ne0$ である。もし $V=0$ なら (17) より $(\mu-b)W=0$ となり (7) に反する。第一列を $V$ とする行列式を取る。剰余環内で $X^2=s_I X-i$ なので

$$
\begin{aligned}
4(\mu-b)\det(U,W)&=4\det(V,[XV]_I)\\
&=(2p+s_Iq)^2+(4i-s_I^2)q^2>0 .
\end{aligned}\tag{18}
$$

従ってすべての実現で行列式は正となる。(16) のモニック除算で $H$、(4) の $XH$ による除算で $N$ が決まる。最後に (3) ですべての規格化差が復元される。以上で定理が従う。□

### 候補の検査

除算や符号条件が成立しない候補は除外する。残った候補は四つの差を九次に斉次化して零を加え、相異性、最大公約数、(1) とラベル付き分割条件を直接検査できる。(15) の根だけでは存在は従わない。

### 根和を使うもう一つの復元

**命題1**　$a,b$ と $F,H,I,J,L$ の根和を固定する。このとき $s_N,s_O$ のいずれか一つで配置が決まる。同じ固定データを持つ異なる二配置について $(s_N-s_N^\prime)(s_O-s_O^\prime)>0$ である。

**証明**　$g=1-b$, $q=a-1$, $x=1-\lambda$, $y=1-\rho$, $z=\sigma-1$, $C_1=\alpha+c$ と置く。(7)、(12) よりすべて正である。帽子は1での値、例えば $\hat f=F(1)$ を表す。1での四つの差は $(0,0,-W,-W)$ で、$W=qg\hat f\hat h\hat n$ である。(3) と行 $11,65,59,75$ から順に次を得る。

$$
\begin{gathered}
\hat h\hat n=d\hat j\hat o,\quad gd\hat f=\hat i\hat h,\quad qd\hat f\hat o=\hat h\hat l\hat n,\\
\hat n x=2dg\hat f,\quad qg\hat h=2\hat i\hat j z,\quad
 qg\hat n=\hat l\hat o y,\quad \hat o C_1=2q\hat f .
\end{gathered}\tag{19}
$$

七つの左辺と右辺の比を順に $(1,1,-1,-3,-1,1,3)$ 乗して掛け合わせる。$c=jl/o$ には (10) を使う。

$$
2d^2g^4 z C_1^3=q^4x^3y,\qquad c^4=\frac{\mu^3\rho^3\tau^5\sigma}{a^3b^5}.\tag{20}
$$

ここで $d=\mu+1-s_I+s_L-s_H$ である。第一式の左辺は $\mu>0,\sigma>1,d>0,C_1>0$ の範囲で $\mu,\sigma$ のどちらについても狭義増加し、いずれを増やしても正の範囲にとどまる。右辺は固定されている。一方が等しければ両方が等しく、(6)、(10)、(3) で復元が終わる。異なる場合には二変数は逆向きに変化する。(6) の符号から主張が従う。□

$\mu$ 固定時の (20) は $\sigma^{1/4}$ の七次式、$\sigma$ 固定時は $\mu^{1/4}$ の17次式になる。いずれも正の四乗根を使う。

## 3　倍率環の単元

ここからは (2) に対応する分割次数を固定し、実順序から独立に複素数上で議論する。記号を改める。[2, 第3節] に従い $G=\xi$, $K=\xi-1$, $M=\infty$ とし、方向を $(u,v,[x:p:y:q])$ とする。長さ3の場合の倍率環と端点関係は次のとおりである。

$$
\begin{gathered}
 R=\mathbb C[r]/(\Gamma),\qquad \Gamma\text{ monic},\quad \deg\Gamma=3,\quad \Gamma(0)\ne0,\\
 K_0=(1+u^2)x+(1-2u)p=(1+v^2)y+(1-2v)q,\\
 \ell=K_0+p+q-2x-2y,\qquad uvxpyqK_0\ell\ne0 .
\end{gathered}\tag{21}
$$

[4, (16)～(19)] を用い、$\alpha=rup$, $\beta=1-rvq$, $A=\xi-\alpha$, $B=\xi-\beta$ とする。前節の差と区別するため $\xi$ に関する三次式には $P_*,Q_*$ と星を付ける。

$$
\begin{gathered}
 I=\xi K+r((1-\xi)x+\xi q),\quad L=\xi K+r((1-\xi)p+\xi y),\\
 W=ru^2x-\xi,\qquad V=K+rv^2y,\\
 P_*=\frac{L^2W+A^2IK}{r\xi},\qquad Q_*=\frac{I^2V-B^2L\xi}{rK},\qquad D=P_*-Q_* .
\end{gathered}\tag{22}
$$

次式の0と1での評価は $\xi$ に関するものである。$a,b,c,d,h,j$ は $r$ の一次以下の多項式であり、これらと筆記体の多項式の添字は $r$ の係数を表す。

$$
\begin{gathered}
(a,b,c,d)=r^{-1}(D(0),D(1),Q_*(0),Q_*(1)),\\
h=[\xi^2]D=-K_0+h_1r,\quad j=[\xi^2]Q_*,\quad Z=h(j+\ell)-\ell r(b-a),\\
\mathcal F=h(ad-bc)-\ell ab,\quad
\mathcal G=aZ-h^2c,\quad \mathcal J=b(Z+\ell h)-h^2d .
\end{gathered}\tag{23}
$$

筆記体の三多項式はすべて $\Gamma$ の定数倍である。[4, 定理2とその証明] より $h_1\mathcal G_0\mathcal J_0\ne0$ である。

**定理2**　長さ3のすべての複素倍率ファイバーで $h$ は $R$ の単元である。非被約の場合を含む。

### 共通モニック二次式

**証明**　[1, (6)～(8)] に従い $R[\xi]$ で $T=(AIO-BLN)/F$ とする。[1, (3)] より $JL+AFK$ は $\xi,O$ で、$HI+BF\xi$ は $K,N$ で割り切れる。各組は単位イデアルを生成する。先頭項を比べる。

$$
JL+AFK=\xi O(2\xi+c_P),\qquad HI+BF\xi=KN(2\xi+c_Q).\tag{24}
$$

[1, (8)] に代入し、モニック因子だけを消去する。(21) を用いて (22) を展開すると共通の先頭係数が得られる。

$$
\begin{gathered}
 rP_*=T(2\xi+c_P),\qquad rQ_*=T(2\xi+c_Q),\\
 [\xi^3]P_*=[\xi^3]Q_*=\ell,\qquad [\xi^2]T=r\ell/2 .
\end{gathered}\tag{25}
$$

$U=2T/(r\ell)$、$C=\ell c_Q/2$ と置く。$U$ はモニック二次式である。$f=U(0)$、$g=U(1)$ とし、(23) と比較する。

$$
\begin{gathered}
 D=hU,\quad Q_*=U(\ell\xi+C),\quad h=\ell(c_P-c_Q)/2,\\
 hf=ra,\quad hg=rb,\quad fC=rc,\quad j=C+\ell(g-f-1),\\
 Z=hC,\qquad hc=aC .
\end{gathered}\tag{26}
$$

最後の等式で約分に用いたのは単元 $r$ だけである。$h$ が非単元なら零点 $r_*=K_0/h_1$ は $\Gamma$ の根である。そこで $hf=ra$ を評価すると $a(r_*)=0$ となる。多項式環 $\mathbb C[r]$ で $a=hA_*$ と書いて次を作る。

$$
S=A_*Z-hc,\qquad hS=\mathcal G .\tag{27}
$$

$\mathcal G$ が非零三次式なので $S$ は非零二次式である。一方 $R$ では (26) により $S=A_*hC-hc=aC-hc=0$ となる。従って $\Gamma$ が $S$ を割ることになり矛盾する。$R$ 内で $h$ による約分は一度も行っていない。□

### 三つの三次式が同じ環を決定する

**系1**　一次以下の三多項式 $a,b,h$ はどの二つも複素数上一次独立である。次の非消失条件と復元式が成り立つ。

$$
\begin{gathered}
 \mathcal F_0\mathcal G_0\mathcal J_0(\mathcal J_0-\mathcal G_0)\ne0,\qquad
 \Gamma=\frac{\mathcal F}{\mathcal F_3}=\frac{\mathcal G}{\mathcal G_3}
 =\frac{\mathcal J}{\mathcal J_3},\\
 K_0\mathcal F_0(\mathcal J_0-\mathcal G_0)=h_1\mathcal G_0\mathcal J_0 .
\end{gathered}\tag{28}
$$

**証明**　定理2より $\Gamma(r_*)\ne0$ である。$\mathcal G,\mathcal J$ はともに $\Gamma$ の非零定数倍なので、$r_*$ で消えない。この点では (23) より $(\mathcal F,\mathcal G,\mathcal J)=-\ell(ab,r_*a(b-a),r_*b(b-a))$ となる。従って $a,b,b-a$ と $\mathcal F$ はこの点で非零である。三つの三次式はすべて $\Gamma$ の非零定数倍である。$m=\mathcal J_0/\mathcal G_0$, $n=\mathcal F_0/\mathcal G_0$ と置くと

$$
m=\frac{b(r_*)}{a(r_*)}\ne0,1,\qquad
 n=\frac{m}{r_*(m-1)},\qquad b=ma+nh .\tag{29}
$$

最後の等式は、(23) から得る恒等式 $b\mathcal G-a\mathcal J=h\mathcal F$ に $\mathcal J=m\mathcal G$ と $\mathcal F=n\mathcal G$ を代入し、$\mathbb C[r]$ で $\mathcal G$ を約分すれば従う。$a(r_*)\ne0$ と $mn\ne0$ により各組は一次独立である。$n$ の式から $K_0 n(m-1)=m h_1$ を得るので (28) が従う。□

### 一次以下の恒等式

$P=h(d-mc)-\ell b-nZ$ とすると代入により $\mathcal J-m\mathcal G=-hP$ となる。従って $\mathbb C[r]$ で $P=0$ である。ここに $K_0 n(m-1)=m h_1$ を用いると

$$
d-mc=nj+\ell(2n-n^2r-ma/K_0).\tag{30}
$$

実際 $b-nr(b-a)=h[-ma/K_0+n(1-nr)]$ なので約分できる。$R$ 内では場合分けなしで $U,C$ が復元できる。

$$
U=\xi K+rh^{-1}((1-\xi)a+\xi b),\qquad C=Zh^{-1}.\tag{31}
$$

## 4　端点での復元

**命題2**　長さ3では $a,b,c,d+b,C,C+h+\ell$ はすべて $R$ の単元となる。特に次に示す倍率はいずれも排除される。

$$
\Gamma(1/(v^2y))\,\Gamma(1/(u^2x))\ne0.\tag{32}
$$

**証明**　[1, (3)] の開条件により有限因子の各対の終結式は単元である。従って $\xi,K$ 以外の因子の0と1での値は単元である。$\xi K$ が $AIO+BLN$ を割るので、$\xi K$ を法として $FT\equiv2AIO$ となる。従って $T(0),T(1)$ は単元である。(26) と定理2により $a,b$ も単元となる。[1, (6)] を書く。

$$
HT=INV-AB\xi O,\qquad JT=ABKN+LOW .\tag{33}
$$

第一式を0、第二式を1で評価すると $V(0),W(1)$ が単元となり (32) を得る。(22) より $c=-x^2 V(0)$、$d+b=y^2 W(1)$ である。最後に (26) から $rc=fC$、$r(d+b)=g(C+h+\ell)$ を得る。□

### 基本恒等式の係数

$I,L,N,O,H,J,F$ の $\xi$ の係数を順に $i,l,n,o,H_s,J_s,F_s$ とする。ここで $n$ は本節内の記号である。[1, (3)] より係数 $\lambda$ は単元であり、次式を満たす。

$$
HKN-\xi JO=\lambda IL,\qquad \lambda=H_s-J_s-1+n-o .\tag{34}
$$

### 二つの平方関係

(24) の三次と $FT=AIO-BLN$ の四次を比べる。$i=r(q-x)-1$, $l=r(y-p)-1$ を使って次を得る。

$$
\begin{aligned}
 c_P&=J_s+l+F_s-\alpha-1-2o,\\
 c_Q&=H_s+i+F_s-\beta-2n+2,\\
 \Delta&=n-o=i-l-\alpha+\beta-r\ell/2 .
\end{aligned}\tag{35}
$$

(35) により (34) から各傾きを消去すると、既知の一次以下の多項式を得る。

$$
\lambda=-2h/\ell+r\big(2(q-x-y+p)-4up-4vq-3\ell/2\big).\tag{36}
$$

[1, (14)] の端点座標に倍率 $r$ を掛けて単元 $s,\tau$ を導入する。これらは $\xi K$ を法とする合同式から存在し、開条件により単元となる。

$$
\begin{array}{c|cc}
 &0&1\\\hline
 N&-ruxs&(\alpha-1)\tau\\
 O&\beta s&rvy\tau
\end{array}\tag{37}
$$

(24) の右の式を0、左の式を1で評価すると $H(0)=us c_Q$、$J(1)=v\tau(2+c_P)$ となる。(34) に代入する。

$$
s^2=\eta=\frac{\ell\lambda rp}{2Cu^2},\qquad \tau^2=\zeta=-\frac{\ell\lambda rq}{2(C+h+\ell)v^2}.\tag{38}
$$

第二式の負号は (34) の $-J(1)O(1)$ による。除算は命題2により正当である。両右辺は方向から (28) の三次式を法として計算できる。

### 二つの端点単元の消去

$S=rux+\beta$、$T_1=\alpha-1-rvy$ と置く。(37) より $N,O$ の傾きの差は $Ss+T_1\tau$ である。次のように二度平方して両未知数を消去する。

$$
\Delta=Ss+T_1\tau,\qquad (\Delta^2-S^2\eta-T_1^2\zeta)^2=4S^2T_1^2\eta\zeta .\tag{39}
$$

もう一つの検査では平方前の符号を利用する。$FT\equiv2AIO$ と (26) により $F(0)=f_0s$、$F(1)=f_1\tau$ である。ただし

$$
f_0=-\frac{4upx\beta h}{\ell a},\qquad f_1=\frac{4(1-\alpha)qvyh}{\ell b}.\tag{40}
$$

[1, (3)] より $J(0)=-uF(0)$、$H(1)=-vF(1)$ である。モニック二次式 $Q$ の傾きは $Q(1)-Q(0)-1$ である。これを (35) の最初の二式に代入し (39) を合わせる。

$$
\begin{gathered}
 \mathcal M\,(s,\tau,-1)^{\mathsf t}=0,\qquad \det\mathcal M=0,\\
 \mathcal M=\begin{pmatrix}
 (u-1)f_0+2\beta & v(2+c_P-2ry)+f_1 & c_P-l+\alpha+1\\
 -u(c_Q+2rx)-f_0 &(1-v)f_1+2(1-\alpha)&c_Q-i+\beta-2\\
 S&T_1&\Delta
 \end{pmatrix}.
\end{gathered}\tag{41}
$$

余因子行列を左から掛けて最終成分を取る。これで冪零元があっても行列式の式が従う。(39)、(41) はいずれも $R$ 内の必要条件であり、各剰余の三つの係数がすべて消えなければならない。条件間の独立性は仮定しない。

## 5　共通因子の次数の一様上界

$K_0=5$ と規格化する。[4, (31)] の座標 $X,Y$ は一意であり、次式を満たす。

$$
\begin{aligned}
x&=4+(2u-1)X,&p&=2u+1+(1+u^2)X,\\
y&=4+(2v-1)Y,&q&=2v+1+(1+v^2)Y .
\end{aligned}\tag{42}
$$

[3, (31)～(33)] の26多項式を記載順に取り、$X,Y$ に関する次数が $d$ の各式に次数 $9-d$ 以下の全単項式を掛ける。乗数と列を全次数、次いで $X$ の指数の昇順に並べる。55次行列 $A_0$ の行列式 $D_0$ の二次数は [4, 命題1] より $(380,382)$ である。次のように置く。

$$
\begin{gathered}
 L_6(s)=7s^6-3s^5-13s^4+37s^3-44s^2+28s-8,\\
 \omega(s)=s(s+1)(2s-1)(s^2+1)L_6(s),\quad
 \Phi(s)=\omega(s)^4s^5(s^2+1)(2s-1),\\
 H(u,v)=(u^2-1)v-u^2,\qquad P^*(u,v)=P(v,u),\\
 E=\frac{D_0}{\Phi(u)\Phi(v)(u-v)HH^*},\qquad F(u,v)=\frac{E(u,v)}{u^2-1}.
\end{gathered}\tag{43}
$$

第5、6節の $H,F$ は (43) の端点多項式を表す。[4, 定理4] により $E,E^*$ は互いに素な必要式で、$E$ の二次数は $(324,326)$ である。

**定理3**　$F$ は整数係数で二次数 $(322,326)$ である。長さ3の各端点対で $F,F^*$ はともに消える。各変数で斉次化した後、どちらかを複素射影直線上の任意の点に固定すると、他方に関する最大公約数の次数は、重複度と無限遠を含めて高々212である。

### 追加因子の除去と二つの小行列式

**証明**　[4, (33)] に従い $A_0$ の列 $X^iY^j$ を整数多項式環で $\omega(u)^{\max(i-7,0)}$ により割る。対象は $X^8,X^8Y,X^9$ である。この後に $u=\pm1$ を代入する。axes139.py で各列の整除と次の整数行列式を確認する。

$$
\left.(D_0/\omega(u)^4)\right|_{u=\pm1,\,v=k}=0,\qquad k=2,\ldots,328 .\tag{44}
$$

この商で $E$ に掛かる因子は各点ですべて非零である。従って次数326以下の $E(\pm1,v)$ が327点で消え、整除が従う。(43) の除数はすべて原始的なのでガウスの補題から整数係数性が従う。$F,F^*$ は引き続き互いに素である。[2, 定理3] により $1,u^4,v^4$ が相異なるので必要性は保たれる。

第二パラメータを固定する。両軸に同じ可逆な射影変換を施す。アフィン表示で次のように書く。

$$
\begin{aligned}
 A(z,w)&=z^{326}w^{322} F(2+1/w,2+1/z),\\
 B(z,w)&=z^{322}w^{326} F(2+1/z,2+1/w).
\end{aligned}\tag{45}
$$

行は $z^{109}A,\ldots,A$、次に $z^{113}B,\ldots,B$ とする。$j=0,212$ に対し、次の順の列で作る行列式を $M_j$ と書く。

$$
z^{435},z^{434},\ldots,z^{213},z^j,\qquad 110+114=224 .\tag{46}
$$

特殊化した二式が次数213の斉次共通因子を持てば、224本の斉次行はすべてその435次の倍数の空間に属する。この空間の次元は $435-213+1=223$ である。従って両小行列式が消える。二式がともに零になる場合も同じである。複素数上ではより高次の共通因子は213次の因子を含む。

### 有限体上の証明書

$w$ について各群の行の斉次次数は順に322と326である。素数 $p_0=998244353$ で証明書は次を与える。

$$
\begin{gathered}
 d_0=110\cdot322+114\cdot326=72584,\\
 ([w^{d_0}]M_0,[w^{d_0}]M_{212})\equiv(867625184,23377527)\pmod{p_0},\\
 \gcd_{\mathbb F_{p_0}[w]}(M_0,M_{212})=1 .
\end{gathered}\tag{47}
$$

両式の還元は次数 $d_0$ を保ち、射影的共通根を持たない。従って両小行列式の整数斉次終結式は $p_0$ を法として非零であり、複素数上でも非零である。これにより無限遠を含む固定 $w$ で、213次以上の共通因子をすべて排除できた。二パラメータを交換して反対側も従う。□

### 二変数入力の計算

(47) の再現手順を記す。bivariate139.py は endpoint137.py を用いて [3] の行を構成する。$p_0$ を法とし、$k=2,\ldots,328$ に対して $u=k$ と固定する。各切断で $D_0(k,v)$ を500から882までで補間し、883でも確認する。次数低下があっても上界382で十分である。(43) の $u^2-1$ を含む全除数で割り、除数が非零で剰余が零であることを確認する。

最初の323切断で $F$ の $323\times327$ 個の係数が決まる。残る四切断で照合する。逆方向では $v=2,3,5,11$ の各切断で次数380を使い、500から880までで補間し881で確認する。全105621係数を同梱の表と比較する。

(45) の変換には二つの二項係数行列を使う。次数上界を $d$ とすると $0\le i,j\le d$ の成分は

$$
[z^i]z^d(2+1/z)^j=\begin{cases}\binom{j}{d-i}2^{j-d+i}&j\ge d-i,\\0&j<d-i.\end{cases}\tag{48}
$$

### 小行列式の全係数の計算

minors139.py は素体で $N=2^{17}=131072$、$\theta=3^{(p_0-1)/N}$ とし、$\theta^{N/2}=-1$、$\theta^N=1$ を確認する。変換後の係数を基数2の変換で $w_k=3\theta^k$ において評価する。$d_0<N$ なので次の逆変換が厳密に使える。

$$
[w^i]M_j=3^{-i}N^{-1}\sum_{k=0}^{N-1} M_j(w_k)\theta^{-ik},\qquad 0\le i<N .\tag{49}
$$

各行列式について $e=212$ とし、次数 $m>n\ge e$ の二多項式 $a,b$ を取る。$a$ に対し0から $n-e-1$、$b$ に対し0から $m-e-1$ まで単項式を掛け、各群で指数の降順に並べる。列は $m+n-e-1$ から $e+1$ までの降順と最後の $j$ とし、行列式を $L_j(a,b)$ と書く。$(326,322)$ では (46) である。$n>e$ で $r=a\bmod b$ とし、$\deg r=n-1$ なら

$$
L_j(a,b)=(-1)^{(m-e)(n-e)} b_n^{m-n+1} L_j(b,r).\tag{50}
$$

実際、$a$ の行から商に対応する $b$ の倍を引く。必要な最大指数は $m-e-1$ である。二群を交換し、先頭 $m-n+1$ 列で展開すると最初の $m-n+1$ 行だけが寄与し、三角部分の対角は $b_n$ となる。$n=e$ での値は $b_e^{m-e-1}b_j$ である。全節点で次数は326、322から一つずつ212まで下がる。全次数と符号、72584次を超える係数の消失、保存した145170係数と (47) を照合する。

追加検査 direct139.py では $w=1,2,5,17,1234,99999$ の計12個の行列式を直接計算する。$w=0$ での射影的最大公約数の次数は $p_0$ を法として212である。標数零での達成は主張しない。

## 6　方向数と対角因子

**系2**　$v$ を固定し、$(u,v)$ で長さ3を与える相異なる方向数を $d(u)$ とする。$d(u)>0$ となる $u$ は高々212個、$d(u)\ge8$ となる $u$ は高々26個である。$u,v$ を交換しても同様である。

**証明**　最初の主張は定理3から従う。方向を数えるため境界因子を残す。$\Psi(s)=s^5(s^2+1)(2s-1)$ と書く。[4, (33)] と (43) より

$$
\begin{gathered}
 c_{ij}=\omega(u)^{\max(i-7,0)}\omega(v)^{\max(j-7,0)},\qquad A_0=A_1\operatorname{diag}(c_{ij}),\\
 D_1=\det A_1=\Psi(u)\Psi(v)(u-v)HH^*(u^2-1)F .
\end{gathered}\tag{51}
$$

$(c_{ij}X^iY^j)$ は $A_1$ の核に属し、$\omega(u)\omega(v)=0$ でも全次数7以下の全単項式を保つ。$k=\min(d(u),8)$ 個の相異なる方向の評価ベクトルは一次独立である。一点を他の点から分離するには、他の各点で消えて選んだ点では消えない一次式を $k-1$ 個掛ければよい。

この点に特殊化した正方行列 $A_1$ の右零空間の次元は $k$ 以上である。左零空間も同じ次元を持つので、定数係数の可逆な行操作により、この点で $k$ 行を零にできる。$v$ を固定すると、この $k$ 行の各成分は当該点に対応する $u$ の一次因子で割り切れる。従って $D_1$ は少なくとも $k$ 次で消える。鏡映は方向の全単射を与えるので、$D_1^*$ にも同じ議論が適用できる。許容点では (21)、[2, 定理3]、[4, 定理3] より $HH^*F$ 以外の因子は単元であり、鏡映側も同様である。$HH^*$ の固定切断は次数3以下の非零多項式である。従って $D_1,D_1^*$ の消失次数の小さい方は $HH^*$ の消失次数と $F,F^*$ の最大公約数の消失次数の和である。これを足すと

$$
\sum_{u:\,d(u)>0}\min(d(u),8)\le212+3=215,\qquad \lfloor215/8\rfloor=26 .\tag{52}
$$

これで第二の上界が従う。□

### 一変数必要式

二つの射影直線の斉次座標を $U,V$ とし、二重斉次化した式にも同じ記号を使う。互いに素であるため $U$ に関する終結式は非零である。二次数が正確なので無限遠に共通因子はない。対角上で恒等的に消えれば対角が共通因子になるため、対角制限 $D$ も非零である。(53)、(54) の次数はいずれも斉次次数であり、アフィン座標では次数が下がることがある。

$$
\begin{gathered}
 \mathcal R(V)=\operatorname{Res}_U(F,F^*),\qquad D(V)=F(V,V),\\
 \deg\mathcal R=322^2+326^2=209960,\qquad \deg D=322+326=648 .
\end{gathered}\tag{53}
$$

**系3**　次の商は非零斉次式である。対角外のすべての共通零点の第二座標で消え、従って長さ3のすべての第二端点で消える。

$$
\mathcal Q(V)=\mathcal R(V)/D(V),\qquad\deg\mathcal Q=209312 .\tag{54}
$$

**証明**　両式に単項式を掛けて全体を647次にそろえた行からなるシルベスター行列を $S(V)$、647次の単項式列を $e(U)$ とする。$S(V)e(V)$ の各成分は $D$ で割り切れる。余因子行列を掛けると各成分について $D\mid\mathcal R e_j$ を得る。各 $e_j$ の最大公約数は1なので整除が従う。

対角外の共通零点 $(U,V)$ で $e_j(V)\ne0$ となる $j$ を選ぶ。第 $j$ 列を多項式列 $S(V)e(V)/D(V)$ で置き換える。新しい行列式は $e_j(V)\mathcal Q(V)$ に等しい。次のベクトルを考える。

$$
e_j(V)e(U)-e_j(U)e(V)\tag{55}
$$

単項式が射影点を分離するため、このベクトルは非零である。$D(V)=0$ なら元の行列の核に属し、第 $j$ 成分が零なので列置換後も核に残る。$D(V)\ne0$ なら元の終結式から直ちに結論が従う。□

### 結果の範囲と再現手順

実配置の議論では $a,F,J$ を固定したときの有限復元を与えた。順序 $\mathtt{AGkbM}$ の実現可能性は未解決である。複素側では $h$ と $\Gamma$ が共通根を持つ分岐を排除した。$h$ の零点以外で $\Gamma$ が重根を持つ可能性は残る。

(46) の二つの小行列式は固定端点ごとの上界を与え、(54) は対角外の全共通零点の射影に関する式である。(54) のアフィン次数は高々209312である。この終結式を完全展開しておらず、長さ3のファイバーの全排除も行っていない。

### 計算の再現

展開先の直下で次のコマンドを実行する。

    python -B code/replay.py --full

13本の検査で、実側の係数恒等式、倍率環、(44) の二つの特殊化、(43) の $F$ と (47) の小行列式の法 $p_0$ における全係数表、文書を照合する。行列式の直接計算と補間は二変数データを共有する。整数商の検査と、重ならない評価点集合で小行列式を別実装により再計算する手順は README.md に記した。先行版検査では引用した配布物と継承行列コードを照合する。証明は引用した定理を前提とする。

## 参考文献

1. Okino, K. (2026). Generative Structural Theory v3.119 — Five Coordinates and Residual Surfaces for Five Binary Forms of Degree Nine. SD Lab LLC. DOI 10.5281/zenodo.25507250
2. Okino, K. (2026). Generative Structural Theory v3.129 — Distinct Fourth Powers and Nonzero Constant Terms for Five Binary Forms of Degree Nine. SD Lab LLC. DOI 10.5281/zenodo.25560048
3. Okino, K. (2026). Generative Structural Theory v3.137 — Nineteen Distinct Split Roots and Bounds on Endpoint Values for Five Binary Forms of Degree Nine. SD Lab LLC. DOI 10.5281/zenodo.25568004
4. Okino, K. (2026). Generative Structural Theory v3.138 — Seven Nonreal Pairs and Coprime Endpoint Equations for Five Binary Forms of Degree Nine. SD Lab LLC. DOI 10.5281/zenodo.25583349
