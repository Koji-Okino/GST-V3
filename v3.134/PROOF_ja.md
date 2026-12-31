# GST v3.134　確定版　和文証明

五つの二元九次形式における五つの非実共役対と二比固定時の端点方向の一意性

沖野 浩二（Koji Okino）　SD Lab LLC　2026年12月24日

DOI 10.5281/zenodo.25560176　ORCID 0009-0003-9273-9813

### 要旨

零形式を含む相異なる五つの実二元九次形式の最大公約数を1とする。三つずつから作る十個のヴァンデルモンド積の最大公約数の次数が18を超えると仮定する。七つの二次分割因子のうち少なくとも五つは相異なる非実共役根を持つ。二重根が一つあるとき、相異なる実分割標点は高々8個である。符号付き順序の候補を52語から35語に絞り、鏡映で高々29類を得る。

複素倍率ファイバーで長さが3、補助多項式が定数の場合、二比 $p/x,q/y$ に対して端点方向は高々一つである。また除外集合上の補助方程式系と二つの境界座標を用い、摂動による交点重複度を新たに16確保する。比を固定しない方向数上界は606から590に下がる。非被約ファイバーも含む。実現可能性は未解決である。

## 1　非実共役対の個数

要旨の五つの形式を $F_1,\ldots,F_5$ とする。次数の仮定は次の通りである。

$$
\deg\gcd_{i<j<k}\big((F_i-F_j)(F_i-F_k)(F_j-F_k)\big)>18.\tag{1}
$$

分割根は五つの一次因子の根と七つの二次因子の根からなる。符号変化を数えるだけでは二重根を見落とし得る。単根を極に置き、係数を七次まで使って二重根を含む順序を調べる。複素側では実順序を仮定せず、所定の分割次数と長さ3のファイバーの式を用いる。

### 分割次数と場合分け

[4, (2)] の互いに素な分割因子を使う。数字の列で小ブロック $B_C$ を表す。因子 $C$ の各根で、同じブロック内の形式の差はその根の重複度以上の位数で消える。二つのブロックの値は相異なる。

$$
\begin{array}{c|cccccccccccc}
C&A&B&F&G&H&I&J&K&L&M&N&O\\\hline
B_C&1&2&12&13&14&15&23&24&25&34&35&45\\
\deg C&1&1&2&1&2&2&2&1&2&1&2&2
\end{array}\tag{2}
$$

**定理1.** 少なくとも五つの二次分割因子が非実共役根を持つ。二つの二次因子が実根を持つならば、両方の小ブロックが5を含む。二重根があれば相異なる実標点は高々8個で、選んだ代表での符号付き順序は高々35語、鏡映で高々29類である。

**証明.** 連続な持ち上げの半回転に沿い、小ブロックの値が高ければ大文字、低ければ小文字で記す。次の半回転では大小を逆にする。分割次数を保つ置換、向きの反転、持ち上げの選択を除き、奇数重複度の標点の順序は [1, 第7節] の14代表で尽くされる。どの代表にも二次因子の種類は高々二つで、すべて $\{I,L,N,O\}$ に属する。(2) を保つラベル置換は恒等置換と $(12)(34)$ のみで、両方とも5を固定する。二重根がなければこれで結論を得る。

二重根は高々一つである [3, 定理1]。二重根がある場合はこれを一度記し、[4, (15)] の52語から始める。欠字の二次因子はそれぞれ非実共役対である。10標点を持つ語は4語のみである。標点数は常に実射影直線上の相異なる点を数える。

新しい判定は残余根の最初の二つの基本対称式を使う。選んだ極がその行で不可視となり、次数が下がる場合も扱う。

## 2　単根極における三つの係数

成分が $-2$ から2までの整数で和が0、最初の非零成分が正の原始ベクトル $v$ は165本ある。各行に対して次の記号を使う。

$$
P_v=\sum_{i=1}^5 v_iF_i,\qquad b_C=\sum_{i\in B_C}v_i,\qquad
 e=9-\sum_{b_C=0}\deg C .\tag{3}
$$

$b_C=0$ の因子を不可視と呼ぶ。この因子は重複度を込めて $P_v$ を割る。単根の標点 $p$ を無限遠、その次の標点を0とする増加座標 $X$ を選ぶ。極における九次係数の二ブロックの差を小ブロックの値から大ブロックの値を引く順で $c_9$ とする。これは非零である。$b=b_{C_p}$ と書く。

$$
\begin{aligned}
 P_v/c_9&=bX^9-W_v X^8+U_v X^7+\cdots,\\
 (W_v,U_v)&=\sum_{i=1}^4 v_i(W_i,U_i),\\
 (W_i,U_i)&=(-[X^8],[X^7])\big((F_i-F_5)/c_9\big).
\end{aligned}\tag{4}
$$

成分の和が0なので、これら八つの変数を全行で共有する。有限な不可視根のモニック積を $D_v$、その根の第一、第二基本対称式を $T,E$ とする。不可視の二重根は二度数え、極が不可視二次因子の一根なら他方の有限根を含める。非実共役対の和と積を $s_C,p_C$ と書く。

$$
\deg D_v=9-e-\mathbf1_{b=0},\qquad 4p_C-s_C^2>0.\tag{5}
$$

極の直後から読み、語の切れ目を越えるときに大小を反転する。有限標点の符号を $\eta_i$、極の元の符号を $\eta_p^0$ とする。正の無限遠は半回転の終わりなので $\operatorname{sgn}c_9=-\eta_p^0$ である。可視標点 $x_i$ より右にある $D_v$ の実根数を重複度込みで $r_i$ とする。非実対のモニック因子は正だから [4, (6)] と同様に次を得る。

$$
\sigma_i=\operatorname{sgn}\frac{P_v(x_i)}{c_9D_v(x_i)}
 =-\eta_i\eta_p^0\operatorname{sgn}(b_{C_i})(-1)^{r_i}.\tag{6}
$$

$E$ を求めるには、不可視の非実共役対ごとに一つの項 $s_C$ を用いて相異なる位置の対積を合計し、同じ対の内部の積 $p_C$ を各一回加える。不可視の二重根については二位置間の積も数える。

### 可視の極と根の分離

$b\ne0$ のとき、モニック残余 $P_v/(bc_9D_v)$ は $e$ 次である。係数比較から残余根の二つの基本対称式を得る。

$$
z=W_v/b-T,\qquad u=U_v/b-E-Tz.\tag{7}
$$

$e=0$ では $z=0$、$e<2$ では $u=0$ とする。$e=2$ では可視の有限標点ごとに評価する。

$$
\sigma_i\operatorname{sgn}(b)(x_i^2-zx_i+u)>0.\tag{8}
$$

$\sigma_i\operatorname{sgn} b$ の列の両端に $(-1)^e,1$ を加える。符号変化がちょうど $e>0$ 回なら、変化する開区間 $(l_i,r_i)$ に全根 $\rho_i$ が順に一つずつ入る。根は単根で不可視標点との一致を許す。次の根和の条件は、その側の端点がすべて有限のときに使う。

$$
\sum_i l_i<z,\qquad z<\sum_i r_i.\tag{9}
$$

$e\ge2$ なら内側の端点は有限である。根の距離の二乗から次の狭義不等式を得る。

$$
(e-1)z^2-2eu=\sum_{i<j}(\rho_j-\rho_i)^2>\sum_{i<j}(l_j-r_i)^2\ge0.\tag{10}
$$

同じく $e\ge2$ で全根が強制される場合、有限な下端列または上端列を $a$ とし、$A=\sum a_i,B=\sum_{i<j}a_i a_j$ とする。下端なら $a_*=a_e$、上端なら $a_*=a_1$ と選ぶ。$\delta_i=\rho_i-a_i$ はすべて同符号かつ非零である。次式右辺の第一和は非負、第二和は正になる。

$$
u-B-(A-a_*)(z-A)=\sum_i(a_*-a_i)\delta_i+\sum_{i<j}\delta_i\delta_j>0.\tag{11}
$$

### 不可視の極と次数の低下

$b=0$ とする。$b_A=b_B=b_G=b_K=0$ なら $v=0$ なので少なくとも一つの一次標点が可視である。従って商 $J=P_v/(c_9D_v)$ は零多項式ではなく、次数は高々 $e$ である。

$$
[X^e]J=-W_v,\qquad [X^{e-1}]J=U_v-W_vT,\qquad
 L(c)=U_v-W_v(T+c).\tag{12}
$$

$e=0$ の第二係数を0と読むと $L(0)=0$ となる。$e=1$ のときは $\sigma_i L(x_i)>0$ を使う。(6) の有限可視符号だけを並べ、最後の符号を $s$、変化数を $g$ とする。$g=e$ なら有界な変化区間にすべての根が強制される。最高次の符号から (13) の第一不等式を得る。残る二つは根和を用い、$e>0$ のときだけ適用する。

$$
-sW_v>0,\qquad -sL\Big(\sum l_i\Big)>0,\qquad sL\Big(\sum r_i\Big)>0.\tag{13}
$$

$g=e-1$ の場合、最初と最後の可視標点を $x_-,x_+$ とする。符号変化区間の内部は互いに素で、幅の和は $x_+-x_-$ 以下である。空和は0とする。

$$
c_-=x_-+\sum r_i\ \le\ c_+=x_++\sum l_i.\tag{14}
$$

このとき次の二条件がともに必要である。

$$
sL(c_-)>0,\qquad sL(c_+)>0.\tag{15}
$$

$W_v=0$ なら次数はちょうど $e-1$ で、最高係数 $U_v$ の符号は $s$ である。$W_v\ne0$ なら各可視区間内の根数の偶奇は両端の符号で定まる。各変化区間の一根のほかに残る一根は実で、$[x_-,x_+]$ の外にある。全根和を $Z$ とする。残りの根が右なら $\operatorname{sgn} W_v=s$ かつ $Z>c_+$、左なら $\operatorname{sgn} W_v=-s$ かつ $Z<c_-$ である。いずれも $L(c)=W_v(Z-c)$ から (15) が従う。

### 17件の整数恒等式

0を除く有限座標を順に並べ、欠字の和を $F,H,I,J,L,N,O$ の順に、次いで $W_1,\ldots,W_4$ を並べたものを $x$ とする。0から始まる隣接差の正値条件を加える。狭義の一次条件同士の全対積を平方込みで取り、一次等式には $x$ の各成分を掛ける。$p_C,U_i$ を重み2として直接の二次条件と合わせ、正の分母を払う。これらを $S_i>0,E_j=0$ と書く。

$$
\sum_i a_i S_i+\sum_j b_j E_j+\sum_k c_k(\lambda_k^{\mathsf t}x)^2=0,
\qquad a_i,c_k\ge0,\quad \sum_i a_i>0.\tag{16}
$$

各恒等式の左辺は仮定の下で正となり矛盾する。整数重みの絶対値の最大は次の通りである。表に代表、語、0起算の極位置、三つの和の非零重み数を記す。

$$
1729209768212231575291809197827625959968210614543809382.\tag{17}
$$

$$
\begin{array}{r|l|r|rrr}
\text{seed}&\text{word}&p& S & E & \text{squares}\\\hline
10&\mathtt{AGNookIIbM}&0&117&25&0\\
10&\mathtt{AGookIIblM}&4&78&65&0\\
10&\mathtt{AlGookIIbM}&5&85&58&0\\
13&\mathtt{AINbMiKgOO}&7&60&68&17\\
1&\mathtt{AoGkbllM}&3&60&55&0\\
4&\mathtt{AGkIINbM}&3&71&50&0\\
4&\mathtt{AGkIIbMJ}&2&66&64&0\\
4&\mathtt{AGkNIIbM}&2&66&64&0\\
5&\mathtt{AGkImBiJ}&2&64&64&2\\
5&\mathtt{AGkImBil}&2&81&49&0\\
5&\mathtt{AGkNImBi}&1&57&58&0\\
7&\mathtt{AGkNNIbM}&2&66&64&0\\
7&\mathtt{AGkNNbHM}&1&57&58&0\\
7&\mathtt{AGkNNbMJ}&1&68&61&0\\
7&\mathtt{AGkNhNbM}&2&67&62&0\\
7&\mathtt{AGokNNbM}&1&60&57&0\\
8&\mathtt{AGNNkbMl}&1&62&58&0\\\hline
 &17&&1185&980&19
 \end{array}\tag{18}
$$

合計2,184個の非零重みと19本の整数ベクトルを `simple134.json` に収録した。追加の平方を用いる語は2語である。

### 実根を持ち得る二次因子

[1] の代表番号ごとに残存語を記す。

$$
\begin{array}{r|l}
1&\mathtt{AGNkbllM}\quad \mathtt{AGkIbllM}\quad \mathtt{AGkNbllM}\quad \mathtt{AGkblolM}\\
&\mathtt{AGokbllM}\\
2&\mathtt{AGNkbM}\quad \mathtt{AGkIbM}\quad \mathtt{AGkNbM}\quad \mathtt{AGkbHM}\\
&\mathtt{AGkbMJ}\quad \mathtt{AGkbMi}\quad \mathtt{AGkbMl}\quad \mathtt{AGkbiM}\\
&\mathtt{AGkblM}\quad \mathtt{AGokbM}\quad \mathtt{AlGkbM}\quad \mathtt{AoGkbM}\\
4&\mathtt{AGNkIIbM}\quad \mathtt{AGkIIblM}\quad \mathtt{AGokIIbM}\quad \mathtt{AlGkIIbM}\\
&\mathtt{AoGkIIbM}\\
5&\mathtt{AGNkImBi}\quad \mathtt{AGkImBni}\quad \mathtt{AGokImBi}\quad \mathtt{AlGkImBi}\\
&\mathtt{AoGkImBi}\\
7&\mathtt{AGkNNblM}\quad \mathtt{AlGkNNbM}\quad \mathtt{AoGkNNbM}\\
8&\mathtt{AGNNkIbM}\quad \mathtt{AGNNkbMi}\quad \mathtt{AGNNkblM}\quad \mathtt{AGNNokbM}\\
&\mathtt{AlGNNkbM}
\end{array}\tag{19}
$$

[4] と同様に $B$ から逆向きに読み、切れ目を越えた文字の大小を反転する。$(12)(34)$ を施し、大文字 $A$ で始まる持ち上げを選ぶ。代表2の12語が6対をなし、高々 $35-6=29$ 類となる。残存集合が鏡映で閉じているとは仮定しない。二重因子別に数えると次の通りである。

$$
\begin{array}{c|rrrrrrr|r}
\text{marks}&F&H&I&J&L&N&O&\text{total}\\\hline
6&0&1&3&1&3&2&2&12\\
8&0&0&3&0&7&5&8&23\\
10&0&0&0&0&0&0&0&0
\end{array}\tag{20}
$$

6標点なら実根を持つ二次因子は二重因子だけである。8標点では二重因子も、二実単根を持つ唯一の因子も $\{I,L,N,O\}$ に属する。これで定理1を得た。特に $H$ または $J$ が実根を持てば実標点はちょうど6個である。どの場合も重複度を含む実分割根数は高々9である。□

## 3　二比固定時の端点方向の一意性

[2, 第3～6節] の複素倍率の設定を用い、記号を改める。方向 $(u,v,[x:p:y:q])$ と倍率 $\rho\ne0$ に対する端点値 $(I(0),L(0),L(1),I(1))$ は $\rho(x,p,y,q)$ である。倍率ファイバーの長さが3で、補助多項式 $h(\rho)=h_0+h_1\rho$ が定数、すなわち $h_1=0$ の場合を扱う。

$$
t=p/x,\qquad w=q/y,\qquad R=v^2/u^2,\qquad z=y/x.\tag{21}
$$

**定理2.** $t,w$ を固定すると、以下の必要条件スキーム $\mathcal X$ のファイバーの長さは高々1である。従ってこの二比に対し、上記の倍率ファイバーを持つ端点方向は高々一つである。倍率ファイバーが非被約でもよい。

[4, (18)～(21)] の $z$ に関する四つの二次以下の式と開条件を採用する。イデアルは根基を取らず、四式で生成するものを使う。

$$
\begin{gathered}
T=t-1,\quad W=w-1,\quad J=T^2,\quad K=W^2,\quad q_*=tw-2,\\
m=tw-1,\qquad n=(tw)^2-3tw+1,\\
P=R+t(2-tw),\quad Q=1+Rw(2-tw),\quad D=P+RQ,\quad S=Q+Pz .
\end{gathered}\tag{22}
$$

$$
\begin{gathered}
C=PQ(2-t+z(2-w)),\\
U=C+tTD-PS,\qquad V=C+wWDz-QS,\\
a=(1+t)JD+U-JC,\qquad b=(1+w)KDz+V-KC .
\end{gathered}\tag{23}
$$

$$
\begin{aligned}
F&=a^2-4t^2DJU,\qquad G=b^2-4w^2DKzV,\\
H&=KzRU-JV,\\
L&=-JKS(P+Qz)+2KzU+2JV-wKza-tJb+2(t+w)zJKD .
\end{aligned}\tag{24}
$$

$$
\mathcal X=\{(t,w,R,z)\in\mathbb C^4:F=G=H=L=0,\ \ twRPQTWmnDz\ne0\}.\tag{25}
$$

(25) の主開集合上で四式によりスキームを定める。[2, (48)] により対象となる方向は (21) でこのスキームの点に移る。必要条件を満たす点から長さ3の倍率ファイバーが得られるかどうかは別問題である。

### 二つの小行列式

**証明.** $\mathcal X$ に現れる対 $t,w$ を固定する。[2, 定理3] と [3, 定理2] により次が成立する。

$$
\begin{gathered}
s=t+w,\qquad d=tw,\qquad (t-w)(d-2)\Phi\ne0,\\
\Phi=(2-d)(s^3-3ds-4s^2+8d+4s)-2(d-2s+4).
\end{gathered}\tag{26}
$$

角括弧は $1,z,z^2$ の係数行の行列式を表す。[4, (22)] と [2, (50)] を用いる。除算はすべて整除である。

$$
f=\frac{[F,H,L]}{PJKm^2T},\qquad g=\frac{[G,H,L]}{QJKm^2W},\qquad
 h_*=\frac{\operatorname{Res}_z(H,L)}{mPQJ^2K^2}.\tag{27}
$$

$$
k_2=\frac{[F,G,L]}{TWm^2},\qquad
 \deg_R(f,g,h_*,k_2)=(8,8,8,10).\tag{28}
$$

ファイバーの座標環で四つの多項式はすべて0である。係数行列の第0列に第1列の $z$ 倍と第2列の $z^2$ 倍を加えると、全成分が0になる。シルベスター行列にも $z$ の各冪で同じ操作を施せる。(27)、(28) の分母はすべて単元である。

この環で $1,R$ が $\mathbb C$ 上一次独立と仮定する。表の各行ごとに、四つの係数行について $R^0$ 倍から始めて指定本数の連続したシフトを取る。列は $1,R,\ldots,R^{N-1}$ とする。

$$
\begin{array}{c|rrrr|r}
 & f&g&h_*&k_2&N\\\hline
 X_0&3&3&3&1&11\\
 Y_0&4&4&3&0&12
\end{array}\tag{29}
$$

各行列の $N-1$ 本の行は座標環への評価写像の核に入る。像が少なくとも二次元なので核は高々 $N-2$ 次元である。第0列を削除した二つの行列式 $X_0,Y_0$ は消える。

### 積への射影

$(w,t)$ においても二つの行列式が消える。[2, (41)] は $(R,z)\mapsto(1/R,1/z)$ によるファイバーの座標環の同型を与える。開条件は保たれ、$1,R$ の独立性から $1,1/R$ の独立性が従う。

$f,g,h_*,k_2$ の $t,w$ に関する二次数は順に $(15,13),(13,15),(14,14),(21,21)$ である。各行の次数の和から二つの行列式の各変数の次数はそれぞれ147、154以下となる。各軸を7から始める一辺148点、155点の整数格子で評価し、有理数上で補間する。別に各一点を検算する。$t,w,T,W,m,q_*,n$ の順に表の冪で割り、原始部分を $X,Y$ とする。すべて開条件上の単元である。

$$
\begin{array}{c|c|c|c}
 &\text{initial bidegree}&\text{exponents}&\text{final bidegree}\\\hline
 X_0&(130,135)&(0,2,4,6,2,1,12)&(99,100)\\
 Y_0&(132,140)&(0,4,5,8,2,2,12)&(99,100)
\end{array}\tag{30}
$$

$X^\circ(t,w)=X(w,t)$ とし、$Y$ も同様とする。次の三式を対称座標 $s,d$ で表し、原始部分を $\mathcal A,\mathcal B,\mathcal C$ とする。

$$
\frac{X-X^\circ}{t-w},\qquad X+X^\circ,\qquad\frac{Y-Y^\circ}{t-w}.\tag{31}
$$

$t^j+w^j$ を $p_0=2,p_1=s,p_j=sp_{j-1}-dp_{j-2}$ で求め、再代入で検査する。(26) より $t-w$ で割ってよいので三式はすべて消える。$s$ 次数、$d$ 次数、全次数は次の通りである。

$$
(53,87,99),\qquad (54,87,100),\qquad (53,87,99).\tag{32}
$$

従って次の二つの終結式は $d$ を共通根に持つ。特殊化による次数低下があっても、共通有限根の冪のベクトルはシルベスター行列の核に入る。

$$
\mathcal U=\operatorname{Res}_s(\mathcal A,\mathcal B),\qquad
 \mathcal V=\operatorname{Res}_s(\mathcal A,\mathcal C).\tag{33}
$$

### 一つの整数終結式による標数0への移行

入力の $s$ 次数を $a,b$、全次数を $e,l$ とする。シルベスター行列式の各項では各入力から係数を $b,a$ 個ずつ取る。列番号の和から各行のシフトを引くと選択した $s$ 指数の和は $ab$ である。従って $d$ 次数は $be+al-ab$ 以下であり、(33) の上界は順に7784、7685である。

$\mathcal V$ は $d=7,\ldots,7692$ の7686点で整数終結式を計算して厳密に補間し、7693でも照合する。全点で両入力の $s$ 次数が保たれる。次を定める。

$$
\begin{aligned}
 D_1&=d-4,\quad D_2=d-3,\quad D_3=d^2-d+1,\\
 D_4&=d^5-9d^4+18d^3+42d^2-162d+106,\\
 G_0&=d^{14}(d-1)^{512}(d-2)^{112}n^{263}D_1^2 D_2 D_3^2 D_4 .
\end{aligned}\tag{34}
$$

整数多項式の除算と素数 $p_0=1\,000\,003$ による還元から次を得る。上線は還元を表す。

$$
\begin{gathered}
 \mathcal V=G_0 B_0,\quad B_0\in\mathbb Z[d],\qquad
 (\deg\mathcal V,\deg G_0,\deg B_0)=(7397,1176,6221),\\
 (\deg\overline{\mathcal U},\deg\overline{\mathcal V},\deg\overline B_0)
  =(7418,7397,6221),\\
 \gcd(\overline{\mathcal U},\overline{\mathcal V})=\overline G_0/(d-4),\qquad
 \gcd(\overline{\mathcal U},\overline B_0)=1 .
\end{gathered}\tag{35}
$$

(32) の $s$ 次数は還元で保たれるから、還元後の計算は所定のシルベスター行列式の還元になる。$\mathcal U,B_0$ が複素共通根を持てば、Gaussの補題により非定数の原始整数多項式が両者を割る。$\deg B_0$ が還元で保たれるためその因子も同じ次数を保ち、(35) に反する。$\mathcal U$ 自体の $d$ 次数の保存は不要である。

従って $G_0(d)=0$ である。開条件を適用した後に残る部分は $D_1^2D_2D_3^2D_4$ で、次数は12である。法 $p_0$ での最大公約数は1175次だが、整数除算では $D_1$ を二つとも残している。

### 四群の例外因子の排除

$r=3s$ とし、各 $D_i$ について許容されない値 $r=K_i(d)$ を一つ取り除く。

$$
\begin{aligned}
K_1&=K_2=12,\qquad K_3=3(d+1),\\
K_4&=464-578d+26d^2+85d^3-16d^4 .
\end{aligned}\tag{36}
$$

$D_i$ を法として $s=K_i/3$ を代入すると、順に $s^2-4d,s-d-1,s-d-1,\Phi$ が消える。これは $t\ne w,TW\ne0$ または (26) に反する。$E=\mathcal A,\mathcal C$ のそれぞれを $\mathbb Z[d]/(D_i)$ 上でモニック一次式により次のように割る。余りはいずれも0である。

$$
3^{53}E(r/3,d)\equiv(r-K_i)E_i(r,d)\pmod{D_i},\qquad
 \deg_d E_i<\deg D_i.\tag{37}
$$

$D_i(d)=0$ なら二つの商が同時に消える。$V_i=\operatorname{Res}_r(\mathcal A_i,\mathcal C_i)$ とする。各入力の $r$ 次数は還元前後とも52である。

$$
\begin{array}{c|rrrr}
i&1&2&3&4\\\hline
\deg D_i=\deg\overline D_i&1&1&2&5\\
\deg\overline V_i&0&0&104&416\\
\gcd(\overline V_i,\overline D_i)&1&1&1&1
\end{array}\tag{38}
$$

同じGaussの補題の議論で $D_i,V_i$ は互いに素となり、全例外が排除される。従って零環でないファイバーの座標環で $R$ は定数である。この $R$ で四式のうち二行の $z,z^2$ 列の小行列式が非零となる [2, (42)]。$z^2$ を消去すれば $z$ も定数である。局所化した座標環は $\mathbb C$ となる。$x=1$ で [4, (36)] により方向を復元する。

$$
p=t,\qquad y=z,\qquad q=wz,\qquad u=\frac{a}{2tDJ},\qquad v=\frac{b}{2wDKz}.\tag{39}
$$

長さ1という結論は二比を固定した $(R,z)$ のスキームに関するもので、倍率ファイバーの長さは3である。□

## 4　除外集合上で重なる別の分岐

**定理3.** 長さ3かつ $h_1=0$ の複素倍率ファイバーを持つ端点方向は高々590、鏡映軌道は高々295、これらのファイバー長の和は高々1770である。

**証明.** $x=1$ とし [2, 第6節] のトーラス $(u,v,t,w,z)$ を用いる。[4, (38)～(39)] に従い記号を改める。

$$
\begin{aligned}
 a_0&=1+u^2+(1-2u)t,& b_0&=1+v^2+(1-2v)w,\\
 A&=(u^2-1)t^2+2u(1-u)t-1,& B&=(v^2-1)w^2+2v(1-v)w-1,\\
 M&=u^2t(2-tw)+v^2,& N&=v^2w(2-tw)+u^2,\\
 X&=u^2A+zM,& Y&=v^2zB+N,\\
 \Delta&=u^2-v^2z,& d_0&=2-t+z(2-w).
\end{aligned}\tag{40}
$$

$$
\begin{aligned}
 K'&=a_0-zb_0=0,\\
 h'&=A+z^2B+2z\big(u^2+v^2-(u+v)tw+t+w\big)=0,\\
 H'&=X+Y=0,\qquad T'=AN-zBM=0,\\
 P'&=a_0\Delta+d_0X=0 .
\end{aligned}\tag{41}
$$

[2, 第6節] により対象方向は $\Delta=0$ の外の相異なる孤立零点を与える。[3, 定理2] により $t\ne w$ なので、各点の周りに $\Delta=0$ と $t=w$ の両方を避け、他の零点を含まない互いに素な小閉球を取る。次の各支持上の係数を独立に変動させる。

$$
K',\quad h',\quad A,\quad B,\quad M,\quad N,\quad a_0,\quad d_0 .\tag{42}
$$

$\Delta$ を固定し、(40)、(41) の規則で $X,Y,H',T',P'$ を作り直す。係数族の混合体積は [2, (58) および第6節] により860である。正次元成分が共存しても孤立トーラス零点の重複度の和には Bernshtein の上界 [5, 定理A、B] が適用できる。

### 二つの局所方程式の分離

まず [4, (41)] と同じく、十分小さい非零の $\varepsilon$ に対し次の摂動を取る。他の四式は固定する。

$$
h'\longmapsto h'+\varepsilon\Theta,\qquad \Theta=1+v^2w^2z^2 .\tag{43}
$$

[4, (61)] により、選んだ球の外で $\Delta=0$ を避ける孤立解の重複度を156確保できる。二曲線と四直線から28、別の曲線から8、$z$ 座標の両端から各60である。最初の新しい寄与は $\Delta=0$ 上から出発する。

$$
\mathcal Q=a_0(A+B)+d_0AB,\qquad
 d_0(T'-AH')+(A+B)P'=\Delta\mathcal Q.\tag{44}
$$

この恒等式は (42) の係数族全体で成立する。次の [2, (60)] の行列の行列式が $\mathcal Q$ である。

$$
\begin{pmatrix}H'\\T'\\P'\end{pmatrix}
=\begin{pmatrix}1&1&0\\-B&A&AB\\d_0&0&a_0\end{pmatrix}
\begin{pmatrix}X\\Y\\\Delta\end{pmatrix}.\tag{45}
$$

$d_0$ が単元のところで $K',H',P'$ とその時点の $h'$ の式を保つと、$T'$ は $\Delta\mathcal Q$ で置き換えられる。そこで $\mathcal Q$ だけを採用した補助系を調べる。$\Delta\ne0$ の点では両局所イデアルが一致する。$\Delta=0$ 上の段階では補助系の長さだけを主張する。

最後の係数変動により、投影で得る98の寄与を $\Delta=0$ 上に確保しつつ、補助系から得た零点をすべてその外に移す。これが両者を同時に数える理由である。

### 四つの移動点

$\mathcal G=(K',H',P',\mathcal Q)^{\mathsf t}$ とする。次の曲線上ではこの四式と $\Delta,X,Y$ がすべて消える。ここで $s$ は新たな曲線パラメータである。

$$
\gamma(s)=(1+s,(1+s)/s,1,1,s^2),\qquad d_0=1+s^2.\tag{46}
$$

第五式は $p+\varepsilon q=0$ に制限される。

$$
\begin{gathered}
p=(1+s)^2(1+s^2),\qquad q=1+s^2(1+s)^2,\qquad
\operatorname{Res}_s(p,q)=5,\\
\operatorname{disc}_s(p+\varepsilon q)
=16\varepsilon(1+\varepsilon)(17\varepsilon^4+56\varepsilon^3+57\varepsilon^2+25\varepsilon+8).
\end{gathered}\tag{47}
$$

十分小さい非零の $\varepsilon$ で四根は相異なる。任意の固定値 $s$ は高々一つのパラメータでしか根にならない。$0,1,-1$ と $1+s^2$ の両根を避けられる。第一座標で $s$ が復元されるので四つのトーラス点は相異なる。

$\gamma(s)$ における $\mathcal G$ のヤコビ行列を座標の表示順で $J$ とする。行 $K',H',\mathcal Q$、列 $u,v,t$ の小行列式は $4(s+1)^2(s^2+1)^2$ である。

$$
\begin{aligned}
 V&=\gamma'(s),\qquad W=(-s(s+2),2s+1,-2s,2s,0)^{\mathsf t},\\
 L&=((s+1)^2,-s^2,1,0)^{\mathsf t},\qquad JV=JW=0,\qquad L^{\mathsf t}J=0 .
\end{aligned}\tag{48}
$$

従って階数は3である。この点で $L$ を固定してから $L^{\mathsf t}\mathcal G$ を周囲の五変数で二階微分し、ヘッセ行列を $E$ とする。

$$
E[V,V]=E[V,W]=0,\qquad E[W,W]=16s^2(s-1)(s+1)^3\ne0.\tag{49}
$$

小行列式も最後の式も摂動後の四点で非零である。以下の各近傍は固定した非零の $\varepsilon$ に依存してよい。

### 補助系の局所長

$V$ 方向の $h'+\varepsilon\Theta$ の微分は $(p+\varepsilon q)'(s)\ne0$ である。よって $K',H',\mathcal Q$ と摂動した式の四行が滑らかな曲線を切り出す。$V,W$ は一次独立なので、次の接ベクトルを取れる。

$$
Z=W-\frac{\mathrm d(h'+\varepsilon\Theta)[W]}{(p+\varepsilon q)'(s)}\,V.\tag{50}
$$

この曲線上で $L^{\mathsf t}\mathcal G=P'$ である。(48) により周囲の空間での微分が零なので、速度 $Z$ の局所パラメータ表示の加速度項は二階微分に寄与しない。残る項は $E[Z,Z]=E[W,W]\ne0$ である。従って補助系の局所環は一変数の局所環を位数2の関数で割ったものである。

$$
\text{Total auxiliary length}=4\cdot 2=8.\tag{51}
$$

**テイラー展開による検算.** $s$ を固定して座標を $(u,sv,t,z,w)$ とし、$p,q$ も中心で固定する。次の五行を用いる。

$$
s^2K',\quad s^4H',\quad s^2\mathcal Q,\quad s^2(qh'-p\Theta),\quad s^2P'.\tag{52}
$$

最初の四行の先頭四列のヤコビ小行列式は次の通りである。最後の因子の根も有限集合なので (47) の議論で避ける。

$$
D_*=-4s^8(s+1)^3(s^2+1)^2(s^4+3s^3+s^2-1).\tag{53}
$$

余因子接ベクトルの末成分は $D_*$ である。この方向での二次係数列でヤコビ行列の最終列を置き換えると行列式は $2s^2(s-1)(s+1)^3D_*^3$ となる。最初の四成分の二次補正を消去して $D_*$ で割り、局所変数を $w-1$ に直して $D_*^2$ で割る。非零の二次係数が得られ、再び位数2を確認できる。

## 5　二つの新たな境界座標

$z\to0$ の境界には $w$ が有界にとどまらない部分もある。倍率の規格化とは別に局所変数 $\xi$ を用い、次のように置く。

$$
\xi=1/w,\qquad t=\ell\xi,\qquad z=r\xi,\qquad
 (k,g,j,y)=(K',\xi H',T'+H',P').\tag{54}
$$

代入後はすべて多項式になる。特に $A=-1+O(\xi),M=v^2+O(\xi)$ により、$T'$ の極は $H'$ の極と打ち消し合う。$\xi\ne0$ で変形は可逆である。$\xi=0$ における式は次の通りである。

$$
\begin{aligned}
 y&=u^2(r+u^2-1),& k&=2rv-r+u^2+1,\\
 g&=v^2(2-\ell+r(v^2-1)),& h'&=(rv-r+1)(rv+r-1).
\end{aligned}\tag{55}
$$

$uvr\ne0$ で $y=k=g=0$ の順に解き、$j$ に代入する。

$$
\begin{gathered}
 r=1-u^2,\qquad v=-u^2/r,\qquad \ell=1/r,\\
 j=-\frac{u^4 f(u)}{(u-1)^2(u+1)^4},\qquad f(u)=u^4+2u^3-u^2+1 .
\end{gathered}\tag{56}
$$

$$
\operatorname{disc}f=-848,\qquad
 \gcd(f,u(1-u^2)(2u-1))=1,\qquad
 \operatorname{Res}_u(f,1+u^4)=17.\tag{57}
$$

順次用いた偏微分係数 $u^2,2r,-v^2$ は非零である。最後の式は $f$ の各根で単純に消える。従って四式が四つの滑らかな曲線の芽を定め、$\xi$ を局所変数にできる。各中心で $h'=0,\Delta=u^2\ne0$ となる。

### 両端での横断的摂動

四つの曲線に沿う $h'$ の微分を求めるため、それらの上で恒等的に消える式を引く。

$$
\widetilde h=h'-\tfrac12(rv+r-1)(k-y/u^2).\tag{58}
$$

(55) から $\xi=0$ で $k-y/u^2=2(rv-r+1)$ が恒等的に成り立つ。従って $\widetilde h$ は局所的に $\xi$ で割れ、曲線に沿う微分は他の座標を固定した偏微分だけで求められる。(56) で評価する。

$$
\frac{\mathrm d h'}{\mathrm d\xi}(0)=
 \partial_\xi\widetilde h(0)=\frac{2u^5(2u-1)}{1-u^2}\ne0,\qquad
 \Theta(0)=1+r^2v^2=1+u^4\ne0.\tag{59}
$$

陰関数定理により (43) は各単純零点を $\xi\ne0$ へ移す。これらは $\Delta\ne0$ の四つの単純トーラス零点である。ここで $w\to\infty$ だが、[4, (46)～(59)] の $z\to0$ 側の60では $w$ が有界である。他の既存群の $z$ は0から離れている。従って重複しない。

ここで $\varepsilon$ を固定する。元の座標で (42) の範囲内で $h'$ に第二の小変動を加える。

$$
h'+\varepsilon\Theta+\delta\Psi,\qquad \Psi=z^2+u^2t^2 .\tag{60}
$$

$(u,v,t,w,z)\mapsto(v,u,w,t,1/z)$ の後 [4, (60)] と同様に単元を払うと $\Theta,\Psi$ が交換され、他の四式は可逆な変形を除き保たれる。鏡映座標で $\varepsilon$ の項は $\varepsilon\xi^2(r^2+u^2\ell^2)$ となり (59) を変えない。ここで $\delta\Theta$ により単純零点を新たに四つ得る。元の座標では $\delta\to0$ で $z\to\infty$ となる。

### 全寄与を一つの系に保つ

$\varepsilon$ を固定する。既存の孤立解と極限で $w$ が発散する四点の周りに、$\Delta=0$ と対象方向の球を避ける互いに素な小閉球を取る。補助系について (46) の四点にも他の全ての球を避けて互いに素な球を取り、そこで $d_0$ を単元に保つ。十分小さい非零の $\delta$ で全寄与を保持する。鏡映した四点はこれらの固定コンパクト集合の外に出る。それらにも $\Delta=0$ を避ける別々の球を取る。

最後に (42) の係数を任意に小さく変動させる。[2, (59)～(61)] と同様に $\Delta=0$ 上で $z=u^2/v^2$ とする。$K',h',X,Y$ への係数射影は全射で、一般のトーラス解数は重複度込みで98である。

$$
(A,M)\mapsto(A+c,M-cv^2),\qquad
 (B,N)\mapsto(B+e,N-eu^2)\tag{61}
$$

(61) は射影を変えず、全投影解で $AB\ne0$ にできる。$d_0$ の定数項を変えて全投影解で $\mathcal Q\ne0$ とする。(45) によりこれらは $\Delta=0$ 上で98の孤立寄与を与える。補助系の球内で $\Delta=0$ なら、$d_0$ が単元なので $P'=0$ から $X=0$、さらに $H'=0$ から $Y=0$ となり、投影解での $\mathcal Q\ne0$ に反する。従って補助系の8の寄与はすべて $\mathcal Q=0$ を保って $\Delta\ne0$ に移る。(44) により、元の系でも同じ局所長を持つ。

各段階で境界球面上の写像度は小摂動で変わらず、複素局所重複度の和に等しい。正次元の解析的零点集合は球内部にコンパクトなまま閉じ込められない。各球で対応する方程式系にこれを適用した後、全寄与が同一の系に共存する。鏡映は固定点を持たない [2, 第6節]。従って次を得る。

$$
\begin{gathered}
\#\{\text{directions}\}\le 860-98-156-8-4-4=590,\\
590/2=295,\qquad 3\cdot590=1770 .
\end{gathered}\tag{62}
$$

定理3が示された。□

### 結論と検算

35語は必要条件を満たした候補であり、実現可能性は未解決である。方向数の評価は定数分岐の長さ3だけを対象とする。複素スキーム全体の総長上界を変更するものではない。

$$
\begin{array}{l|rr}
 &\text{v3.133}&\text{v3.134}\\\hline
 \text{one double, ten real marks}&4&0\\
 \text{one double, all candidates}&52&35\\
 \text{reflection class bound}&46&29\\
 \text{direction bound at fixed }t,w&2&1\\
 \text{direction bound without fixed ratios}&606&590
\end{array}\tag{63}
$$

配布物には整数証明書と密行列による別展開、二つの小行列式の厳密補間と有限体検算、補助系の局所長に対する二つの計算を収録した。境界計算は有理数上の多項式恒等式を用いる。混合体積と既存の156の寄与は [2, 4] からの入力である。

### 参考文献

1. Okino, K. (2026). Generative Structural Theory v3.119 — Five Coordinates and Residual Surfaces for Five Binary Forms of Degree Nine. SD Lab LLC. DOI 10.5281/zenodo.25507250

2. Okino, K. (2026). Generative Structural Theory v3.130 — Endpoint Directions and Real Root Spacing for Five Binary Forms of Degree Nine. SD Lab LLC. DOI 10.5281/zenodo.25560087

3. Okino, K. (2026). Generative Structural Theory v3.131 — Eighteen Distinct Split Roots for Five Binary Forms of Degree Nine. SD Lab LLC. DOI 10.5281/zenodo.25560112

4. Okino, K. (2026). Generative Structural Theory v3.133 — A Nonreal Split and Bounds on Endpoint Directions for Five Binary Forms of Degree Nine. SD Lab LLC. DOI 10.5281/zenodo.25560155

5. Bernshtein, D. N. (1975). The number of roots of a system of equations. Functional Analysis and Its Applications, 9(3), 183–185. [https://doi.org/10.1007/BF01075595](https://doi.org/10.1007/BF01075595)
