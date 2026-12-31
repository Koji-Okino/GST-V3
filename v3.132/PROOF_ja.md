# GST v3.132　九次の五つの二元形式における符号付き順序と端点方向

確定版　沖野浩二　SD Lab LLC　2026年12月24日　DOI 10.5281/zenodo.25560129

零を含む相異なる実二元九次形式5本の最大公約数が1で、10本の三項ヴァンデルモンド積の最大公約数の次数が18を超えるとする。二重根を持つ二次分割因子がちょうど1本の場合、選んだ代表語への挿入で得る1,210語を73語に絞る。鏡映でまとめると高々60類である。二重根での係数、実標点での絶対値、非実根での偏角を比較する。

補助多項式が定数で長さ3の複素倍率ファイバーに対し、$t=p/x,w=q/y$ を固定すると端点方向は高々4個である。比を固定しない場合は、摂動した系で目的の方向の外に交点重複度をさらに28確保し、上界を762から734に下げる。非被約ファイバーを含む。実現可能性は未解決である。

## 1　残る重複度の問題

[3, 定理1] により、重複度込みで19個の分割根は少なくとも18点を占める。18点か19点かを区別するには、二重根が一つの場合を調べればよい。この二重根を無限遠に移し、共通の根和を与える係数の次の係数まで比較する。

第2、3節で実根の順序の候補を列挙する。第4、5節では実根の順序を仮定せず、複素端点方向を数える。二比を固定する場合は一変数の6多項式を、比を固定しない場合はより大きい方程式系の2曲線と4直線を使う。

### 分割因子と符号付き順序

要旨の5本を $F_1,\ldots,F_5$ とする。次数の仮定を明記する。

$$
\deg\gcd_{i<j<k}\big((F_i-F_j)(F_i-F_k)(F_j-F_k)\big)>18.\tag{1}
$$

分割点で5本の値は二つに分かれる。互いに素な分割因子の小さい側のブロック $B_C$ と次数は次のとおりである [1, (1)–(2)]。数字の列はラベル集合を表す。

$$
\begin{array}{c|cccccccccccc}
C&A&B&F&G&H&I&J&K&L&M&N&O\\\hline
B_C&1&2&12&13&14&15&23&24&25&34&35&45\\
\deg C&1&1&2&1&2&2&2&1&2&1&2&2
\end{array}\tag{2}
$$

**定理1.**　二重根を持つ二次分割因子がちょうど1本なら、選んだ14代表で符号付き順序は高々73語である。鏡映対を同一視すると高々60類となる。

**証明**　$A$ から実射影直線を連続な持ち上げで半回転する。小さい側のブロックの値が大きければ大文字、小さければ小文字で記す。次の半回転で符号はすべて逆になる。二重根も含め、相異なる実標点を1回ずつ記す。この語に現れない二次因子は非実共役根を持つ。以下、これを非実対と呼ぶ。

[1, (19)] の原始ベクトル $v$ を使う。各成分が $-2$ 以上 $2$ 以下の整数で、成分和が0、最初の非零成分が正の165本である。辞書順に0から番号を付ける。

$$
P_v=\sum_{i=1}^5 v_iF_i,\qquad b_C=\sum_{i\in B_C}v_i,\qquad
 e=9-\sum_{b_C=0}\deg C .\tag{3}
$$

不可視因子（$b_C=0$）はブロック内での一致により重複度込みで $P_v$ を割る。可視標点での行の値は、非零のブロック差の $b_C$ 倍である。$A,B,G,K$ がすべて不可視なら $v=0$ となるので、全行に可視な一次標点がある。不可視因子を除くと次数 $e$ の非零斉次残余が残る。

### 偶数重複度の標点を一つ挿入する

二重根を消す。次数分布を保つラベルの置換、逆順、持ち上げの選択を考慮すれば、奇数重複度の語は [1, 第3節と data/orbits.tsv] の14代表の一つである。長さ $n$、現れない二次因子が $a$ 本の代表で、現れない文字をいずれかの文字の直後にどちらかの符号で入れる。最後の間隔を含めて $2na$ 通りである。

可視文字の符号に $\operatorname{sgn} b_C$ を掛ける。隣り合う可視文字間で、不可視の単根ごとに、また半回転の継ぎ目を越えるときに比較を反転する。不可視二重根では反転しない。不一致ならその開区間に残余根が必要である。強制区間が $e$ 個を超える語は排除される。ちょうど $e$ 個なら各区間に単根が一つずつあり、不可視標点との一致は許される。

各列は挿入数、符号、係数、対数、偏角の各検査後の残数である。左端は代表語の番号であり、ベクトルの行番号とは別である。

$$
\begin{array}{r|l|rrrrr}
 &\text{seed}&2na&\text{sign}&\text{coeff.}&\text{log}&\text{arg}\\\hline
1&\mathtt{AGkbllM}&84&13&9&7&6\\
2&\mathtt{AGkbM}&70&14&14&14&14\\
4&\mathtt{AGkIIbM}&84&14&11&9&9\\
5&\mathtt{AGkImBi}&84&13&9&8&8\\
6&\mathtt{AGkNNbllM}&90&14&6&2&2\\
7&\mathtt{AGkNNbM}&84&15&10&8&8\\
8&\mathtt{AGNNkbM}&84&14&7&7&6\\
10&\mathtt{AGookIIbM}&90&14&3&3&3\\
11&\mathtt{AIblGkImL}&90&10&6&1&1\\
13&\mathtt{AIbMiKgOO}&90&14&6&2&2\\
16&\mathtt{AIkGlbImL}&90&10&4&2&2\\
22&\mathtt{AllGkIIbM}&90&12&6&4&4\\
23&\mathtt{AllGkNNbM}&90&15&7&3&2\\
39&\mathtt{AmBnnKgOO}&90&16&6&6&6\\
\hline &\text{total}&1210&188&104&76&73
\end{array}\tag{4}
$$

## 2　二重根での係数

二重根 $Q$ を語の向きを保って無限遠に移す。$Q$ の直後から読み、継ぎ目を越えた文字の大小を反転する。最初の有限標点を平行移動で0にする。正の無限遠では $Q$ から半回転したので、元の $Q$ の文字とは符号が逆になる。

九次と八次の係数で小さい側のブロックから大きい側を引いた差を $c_9,c_8$ とする。二重根なのでこの二つの係数は各ブロック内で一定であり、$c_9\ne0$ である。アフィン変数を $X$ として次を置く。

$$
\begin{gathered}
 S=-c_8/c_9,\qquad A_i=[X^7]F_i/c_9,\qquad U_v=\sum_i v_i A_i,\qquad b=b_Q,\\
 P_v/c_9=bX^9-bSX^8+U_v X^7+\cdots .
\end{gathered}\tag{5}
$$

三番目の係数は全行で共有する5変数の一次式であり、$b$ との比例関係を仮定しない。有限の不可視因子をモニックにした積を $D_v$ とする。実の二根は別々の一次因子に分ける。非実対ごとに次を用いる。

$$
X^2-s_C X+p_C,\qquad 4p_C-s_C^2>0 .\tag{6}
$$

$D_v$ の根の第一、第二基本対称式を $T,E$ とし、存在しないものは0とする。$E$ は異なる因子同士の根和の積を全対で加え、さらに不可視の非実対の積 $p_C$ を足したものである。$b\ne0$ のとき、残余 $P_v/(bc_9D_v)$ はモニックである。(5) と比較するとその第一、第二基本対称式が定まる。

$$
z_v=S-T,\qquad u_v=U_v/b-E-Tz_v .\tag{7}
$$

$e=0$ なら $z_v=0$、$e<2$ なら $u_v=0$ を課す。この座標の変数と和はすべて実数である。

### 有限標点での狭義不等式

可視有限標点 $x_i$ のラベルを $C_i$、新しい語での符号を $\eta_i$ とする。右側にある不可視の有限一次因子の本数を $r_i$ とし、実の二根はそれぞれ数える。非実対のモニック二次式は正なので次が成り立つ。

$$
\sigma_i=\operatorname{sgn}\frac{P_v(x_i)}{c_9D_v(x_i)}
 =\eta_i\operatorname{sgn}(b_{C_i})\operatorname{sgn}(c_9)(-1)^{r_i} .\tag{8}
$$

$b\ne0$ のとき、モニック残余の符号はこの標点で $\sigma_i\operatorname{sgn} b$、両端で $(-1)^e,1$ である。$e=2$ では全可視有限標点で次を課す。

$$
\sigma_i\operatorname{sgn}(b)(x_i^2-z_v x_i+u_v)>0 .\tag{9}
$$

符号から $e>0$ 個の根がすべて強制されるとき、左端がすべて有限ならその和は $z_v$ より小さく、右端がすべて有限ならその和は $z_v$ より大きい。さらに $e\ge2$ なら根 $\rho_j$ は相異なる実数なので、次式を得る。

$$
(e-1)z_v^2-2e u_v=\sum_{j<k}(\rho_j-\rho_k)^2>0 .\tag{10}
$$

$b=0$ なら不可視の二重因子は定数になる。有限の除数は次数 $7-e$ なので $P_v/(c_9D_v)$ の次数は $e$ 以下で、$e$ 次係数は $U_v$ である。可視有限標点の間で既に $e$ 回符号が変われば、次数はちょうど $e$ であり、最後の可視標点より先に根はない。$e=0$ も含めて次が成り立つ。

$$
\sigma_{\rm last} U_v>0 .\tag{11}
$$

$b\ne0$ の場合の分母は $|b|$ で払う。隣接標点と根和の狭義一次不等式から、平方を含むすべての二つの積を作る。一次等式には0に固定した点を除く各有限標点、各非実根和、$S$ をそれぞれ掛ける。これらの変数の整数一次結合の平方を選び、弱い不等式として追加する。

### 個々の因子の絶対値

斉次座標の持ち上げを固定し、非実対では互いに共役に取る。異なる点で持ち上げの行列式により $L(i,j)=\log|[i,j]|$ と置き、非実対 $C$ では二根についての和を $L(i,C)$ とする。標点 $i$ でのブロック差の絶対値の対数を $V_i$ とする。全残余根が強制され $e\le2$ である行を因数分解し、可視実標点で評価する。

$$
c_v+\sum_j m_j L(i,j)+\sum_C L(i,C)+\sum_{a=1}^e L(i,\rho_a)
 = V_i+\log|b_{C_i}| .\tag{12}
$$

最初の二つの和は重複度 $m_j$ の不可視実標点と不可視の非実対にわたる。定数の対数 $c_v$ は行ごとに共通である。各残余根は可視標点と異なるので、使う対数はすべて有限である。

実標点4個、または可視実標点3個とその行の強制残余根1個を既知の巡回順に取る。行列式の恒等式から次を得る。

$$
X=|[i,k][j,l]|,\quad Y=|[i,j][k,l]|,\quad Z=|[i,l][j,k]|,\quad X=Y+Z .\tag{13}
$$

$\log X>\log Y,\log Z$ のほか、$(m,a)=(2,1),(3,1),(3,2),(4,1),(4,3)$ に対して重み付き相加相乗平均 [1, (26)] を使う。$b'=m-a$ として次を得る。

$$
m\log X-a\log Y-b'\log Z\ \ge\ \log\frac{m^m}{a^a(b')^{b'}} .\tag{14}
$$

定数には $0<\log 2<\log 3<2\log 2$ を使う。両検査で証明書は、等式と正値式と非負式の整数一次結合が恒等的に0になることを示す。不等式の重みは非負で、少なくとも一つの狭義不等式に正の重みが付く。これは矛盾であり、その語を排除する。

$$
\begin{array}{l|rrrr}
&\text{excluded}&\text{weights}&\text{extra squares}&\text{left}\\\hline
\text{coefficients}&84&7002&19&104\\
\text{logarithms}&28&1619&0&76
\end{array}\tag{15}
$$

## 3　非実分割点における偏角

同じ因数分解を偏角に用いて、$H$ に二重根を持つ次の3語を排除する。表の非実対 $Z$ の一方の根を選ぶ。

$$
\begin{array}{r|l|c}
\text{seed}&\text{order}&Z\\\hline
1&\mathtt{AGkbHllM}&I\\
8&\mathtt{AGNNkbHM}&J\\
23&\mathtt{AllGkNNbHM}&I
\end{array}\tag{16}
$$

選んだ根の持ち上げも $Z$ と書き、$Z=(1,i)$ とする。非実点の持ち上げの実部と虚部は実基底であり、共役点の選択で向きを合わせられる。回転はこの射影点を保つので先頭の角度を0にできる。語の符号を与える持ち上げの半回転を選ぶ。語の長さを $n$ として次を置く。

$$
\begin{gathered}
x(t)=(\cos\pi t,\sin\pi t),\qquad [x(t),Z]=i\exp(i\pi t),\\
0=\theta_0<\cdots<\theta_{n-1}<\theta_n=1,\quad
\delta_s=\theta_{s+1}-\theta_s>0,\quad \sum_s\delta_s=1 .
\end{gathered}\tag{17}
$$

$Z$ で可視であり、残余根 $e$ 個がすべて強制される行を取る。最初の可視実標点を $r$ とする。不可視実標点は元の半回転で、残余根は $r$ からの半回転で持ち上げる。強制区間 $j\to k$ の角度 $\tau$ は次を満たす。

$$
\theta_j<\tau<\theta_k+\mathbf1_{\{k\le j\}} .\tag{18}
$$

非実対の持ち上げを互いに共役に取り、$P_v(X)$ を実定数と $[P,X]$ の積に分解する。$x(\theta_r)$ では $r$ より後の不可視実因子と残余因子がそれぞれ負で、非実対の積は正である。したがって実定数を $b_Z$ で割った符号は $(-1)^{\epsilon_v}$ で、$\epsilon_v$ は次の0または1の剰余である。

$$
\epsilon_v\equiv\mathbf1_{\{r\ {\rm lower\ case}\}}+
\mathbf1_{\{b_{C_r}b_Z<0\}}+\sum_{j>r,\ b_{C_j}=0}m_j+e\pmod 2 .\tag{19}
$$

### 未知の偏角の消去

$Z$ におけるブロック差を $\Delta_Z$ とし、別の非実対 $D$ の持ち上げを $z_D,\bar z_D$ とする。

$$
\begin{aligned}
Y_v&=\epsilon_v+\sum_{j:\ b_{C_j}=0}m_j\theta_j+\sum_{\rm residual}\tau ,\\
\phi_D&=\arg\big([z_D,Z][\bar z_D,Z]\big)/\pi-1 .
\end{aligned}\tag{20}
$$

可視性、互いに素性、残余根が実数であることから $Z$ で用いる行列式はすべて非零である。各実因子は角度に加えて $1/2$ を寄与し、非実対にはその2本分を計上する。$P_v(Z)=b_Z\Delta_Z$ から次を得る。

$$
Y_v+\sum_{D:\ b_D=0}\phi_D+\frac92-\frac{\arg\Delta_Z}{\pi}\equiv0\pmod 2 .\tag{21}
$$

(21) の和は不可視の非実対だけを走る。(18) の左右の端点を (20) に代入し、$\theta_j=\sum_{s<j}\delta_s$ と $1=\sum_s\delta_s$ を使うと、$Y_v$ の下界 $L_v\cdot\delta$ と上界 $U_v\cdot\delta$ を得る。$e>0$ なら両側とも狭義であり、$e=0$ なら両側とも等号である。

(21) の共通項と各非実対の偏角をすべて相殺する整数係数 $c_v$ を取る。同じ行の係数を先にまとめる。$e>0$ の行が少なくとも一つ非零係数で残れば、整数 $k$ があって次が成り立つ。

$$
\begin{gathered}
 L(c)=\sum_{c_v>0}c_v L_v+\sum_{c_v<0}c_v U_v,\qquad U(c)=-L(-c),\\
 \min_s L(c)_s<\sum_v c_vY_v=2k<\max_s U(c)_s .
\end{gathered}\tag{22}
$$

複数の関係 $c_j$ で可能な整数の組 $(k_j)$ を列挙する。先頭のいくつかに整数の重み $\alpha_j$ を付け、狭義性を保ったまま次が成り立てば、その先頭部分を持つ組はすべて排除できる。

$$
\min_s L\Big(\sum_j\alpha_j c_j\Big)_s\ \ge\ 2\sum_j\alpha_j k_j .\tag{23}
$$

### 七つの整数証明

(16) の最初の語について、行番号 $j$ の $Y_v$ を次の三つの和差の中で $[j]$ と略記する。どれも (21) の未知の偏角をすべて相殺する。

$$
\begin{aligned}
 {}[11]+[59]-[0]-[75]&=2k_1\in(0,3),\\
 [3]+[11]+[13]-[0]-[80]-[75]&=2k_2\in(-3,0),\\
 [55]-[3]&=2k_3\in(-1,3).
\end{aligned}\tag{24}
$$

合成した下界ベクトルの各成分から目標値 $2\alpha\cdot k$ を引く。あり得る二つの場合はいずれも全成分が非負になる。

$$
\begin{array}{c|c|c}
 k&\alpha&L(\sum_j\alpha_jc_j)-2(\alpha\cdot k)\mathbf1\\\hline
 (1,-1,0)&(-1,1,1)&(1,0,0,0,3,3,3,3)\\
 (1,-1,1)&(0,1,-1)&(0,2,1,1,1,2,3,3)
\end{array}\tag{25}
$$

代表8と23での各偶数の開区間は順に次のとおりである。

$$
\begin{array}{r|l}
8&(-1,1),\ (0,3),\ (0,5),\ (1,5),\ (-4,2)\\
23&(-2,2),\ (-3,0),\ (0,4),\ (-2,2),\ (-2,2),\ (-2,2)
\end{array}\tag{26}
$$

3語で整数の組は順に2、8、1通りであり、それぞれ2、4、1件の証明が先頭部分によって全体を覆う。重みの絶対値は最大5である。angles132.py に行番号、先頭部分、重みの全データを記し、(18)–(23) の計算を整数で検証する。先の二検査には single132.py と同梱の整数データを使う。

これで (4) の全5列が確定した。二重根の文字別および相異なる実標点数別に残数を示す。

$$
\begin{array}{c|rrrrrrr}
 &F&H&I&J&L&N&O\\\hline
 \#&3&5&10&6&16&16&17
\end{array}\qquad
\begin{array}{c|rrr}
 &6&8&10\\\hline
 \#&14&37&22
\end{array}\tag{27}
$$

### 残る符号付き順序

各語で大小を無視してちょうど1回現れる二次因子の文字が二重根を持つ。左列は (4) の代表番号である。

$$
\begin{array}{r|l}
1&\mathtt{AGNkbllM}\quad \mathtt{AGkIbllM}\quad \mathtt{AGkNbllM}\quad \mathtt{AGkblolM}\quad \mathtt{AGokbllM}\\
&\mathtt{AoGkbllM}\\
2&\mathtt{AGNkbM}\quad \mathtt{AGkIbM}\quad \mathtt{AGkNbM}\quad \mathtt{AGkbHM}\quad \mathtt{AGkbMJ}\\
&\mathtt{AGkbMf}\quad \mathtt{AGkbMi}\quad \mathtt{AGkbMl}\quad \mathtt{AGkbfM}\quad \mathtt{AGkbiM}\\
&\mathtt{AGkblM}\quad \mathtt{AGokbM}\quad \mathtt{AlGkbM}\quad \mathtt{AoGkbM}\\
4&\mathtt{AGNkIIbM}\quad \mathtt{AGkIINbM}\quad \mathtt{AGkIIbMJ}\quad \mathtt{AGkIIbfM}\quad \mathtt{AGkIIblM}\\
&\mathtt{AGkNIIbM}\quad \mathtt{AGokIIbM}\quad \mathtt{AlGkIIbM}\quad \mathtt{AoGkIIbM}\\
5&\mathtt{AGNkImBi}\quad \mathtt{AGkImBiJ}\quad \mathtt{AGkImBil}\quad \mathtt{AGkImBni}\quad \mathtt{AGkNImBi}\\
&\mathtt{AGokImBi}\quad \mathtt{AlGkImBi}\quad \mathtt{AoGkImBi}\\
6&\mathtt{AGkNNIbllM}\quad \mathtt{AGkNNblolM}\\
7&\mathtt{AGkNNIbM}\quad \mathtt{AGkNNbHM}\quad \mathtt{AGkNNbMJ}\quad \mathtt{AGkNNblM}\quad \mathtt{AGkNhNbM}\\
&\mathtt{AGokNNbM}\quad \mathtt{AlGkNNbM}\quad \mathtt{AoGkNNbM}\\
8&\mathtt{AGNNkIbM}\quad \mathtt{AGNNkbMi}\quad \mathtt{AGNNkbMl}\quad \mathtt{AGNNkblM}\quad \mathtt{AGNNokbM}\\
&\mathtt{AlGNNkbM}\\
10&\mathtt{AGNookIIbM}\quad \mathtt{AGookIIblM}\quad \mathtt{AlGookIIbM}\\
11&\mathtt{AINblGkImL}\\
13&\mathtt{AINbMiKgOO}\quad \mathtt{AIbMiKgOOL}\\
16&\mathtt{AIkGlbImLO}\quad \mathtt{AIkGlbNImL}\\
22&\mathtt{AllGNkIIbM}\quad \mathtt{AllGkIINbM}\quad \mathtt{AllGokIIbM}\quad \mathtt{AollGkIIbM}\\
23&\mathtt{AllGkNNIbM}\quad \mathtt{AollGkNNbM}\\
39&\mathtt{AjmBnnKgOO}\quad \mathtt{AmBinnKgOO}\quad \mathtt{AmBnHnKgOO}\quad \mathtt{AmBnnKgOOL}\quad \mathtt{AmBnnKgOjO}\\
&\mathtt{AmhBnnKgOO}
\end{array}\tag{28}
$$

$B$ から逆に読み、継ぎ目で大小を反転し、ブロックのラベルに $(12)(34)$ を施し、大文字 $A$ から始まる持ち上げを選ぶ。この鏡映は代表2、16、22、39を保つ。その $14+2+4+6$ 語は互いに素な13対をなし、検証ログに列挙した。よって高々 $73-13=60$ 類となり、定理1を得る。

**帰結**　$F$ が二重なら $\mathtt{AGkbMf}$、$\mathtt{AGkbfM}$、$\mathtt{AGkIIbfM}$ だけが残り、前二者は鏡映対である。したがって高々2類で、実標点は高々8個である。実標点10個なら $F$ は非実共役根を持つ。いずれの語についても実現を主張しない。

## 4　二比を固定したときの方向数上界4

ここからは (2) の次数で [2, 第3–6節] の倍率構成を複素数体上で使う。記号は複素側で新たに定める。端点方向は $(u,v,[x:p:y:q])$ であり、倍率 $\rho\ne0$ での端点値 $(I(0),L(0),L(1),I(1))$ は $\rho(x,p,y,q)$ である。補助多項式が定数（$h_1=0$）でスキーム長が3のファイバーを扱う。

$$
t=p/x,\qquad w=q/y,\qquad R=v^2/u^2,\qquad z=y/x.\tag{29}
$$

**定理2.**　固定した $t,w$ に対し、以下の $\mathcal X$ 上の組 $(R,z)$ は高々4個である。この二比で該当するファイバーを持つ相異なる方向も高々4個である。非被約ファイバーを含む。

[3, (35)–(38)] を再掲する。求める方向はすべて、$z$ に関する四二次式の共通零点集合の開部分 $\mathcal X$ に点を与える。

$$
\begin{gathered}
T=t-1,\quad W=w-1,\quad J=T^2,\quad K=W^2,\quad q_*=tw-2,\\
m=tw-1,\qquad n=(tw)^2-3tw+1,\\
P=R+t(2-tw),\quad Q=1+Rw(2-tw),\quad D=P+RQ,\quad S=Q+Pz .
\end{gathered}\tag{30}
$$

$$
\begin{gathered}
C=PQ(2-t+z(2-w)),\\
U=C+tTD-PS,\qquad V=C+wWDz-QS,\\
a=(1+t)JD+U-JC,\qquad b=(1+w)KDz+V-KC .
\end{gathered}\tag{31}
$$

$$
\begin{aligned}
F&=a^2-4t^2DJU,\qquad G=b^2-4w^2DKzV,\\
H&=KzRU-JV,\\
L&=-JKS(P+Qz)+2KzU+2JV-wKza-tJb+2(t+w)zJKD .
\end{aligned}\tag{32}
$$

$$
\mathcal X=\{(t,w,R,z)\in\mathbb C^4:F=G=H=L=0,\ \ twRPQTWmnDz\ne0\}.\tag{33}
$$

$\mathcal X$ 上では [2, 定理3] により $tw\ne2$、[3, 定理2] により $t^2\ne w^2$ である。特に $t-w$ は非零である。

### 六つの係数行

$[A,B,C]$ は $1,z,z^2$ の順に係数を並べた行列式を表す。[3, (40)] のうち $R$ に関し八次以下の三つを使う。

$$
f=\frac{[F,H,L]}{PJKm^2T},\qquad g=\frac{[G,H,L]}{QJKm^2W},\qquad
 h_*=\frac{\operatorname{Res}_z(H,L)}{mPQJ^2K^2}.\tag{34}
$$

すべて割り切れ、$\mathcal X$ 上で分母は非零である。列 $(1,z,z^2)^{\mathsf t}$ は二つの行列の核に入り、$H,L$ は共通根を持つ。したがって3式はすべて消える。

$$
s=t+w,\quad d=tw,\quad twTW(t-w)(d-1)(d-2)(d^2-3d+1)\ne0 .\tag{35}
$$

**補題1.**　(35) の下で、$f,Rf,g,Rg,h_*,Rh_*$ の係数を $1,R,\ldots,R^9$ の10列に並べた6行は一次独立である。

**証明**　階数が5以下と仮定する。$t,w$ の交換は八次以下の各式の9係数を反転し、$f,g$ を交換して $h_*$ を反転後に保つ [2, (44)]。6行では全10列の反転と行の置換となる。したがって両順序で六次小行列式がすべて消える。

0始まりで次の列を取る。行列式を $t,w,T,W,q_*,n$ の表の指数による積で割り、整数の内容を除く。各除算は割り切れ、(35) の下で非零な因子だけを使う。

$$
\begin{array}{c|c|c|c}
&\text{columns}&\text{exponents}&(\deg_t,\deg_w)\\\hline
 A_0&012789&(2,2,3,3,2,3)&(54,54)\\
 B_0&016789&(2,2,2,4,2,3)&(53,57)\\
 C_0&456789&(0,2,0,5,1,3)&(59,67)
\end{array}\tag{36}
$$

### 二比の積への射影

$Y^\circ(t,w)=Y(w,t)$ とする。$A_0$ は対称式である。次の対称式を $s,d$ で表し、原始部分を順に $A_1,B_1,C_1$ とする。$t\ne w$ なので三つとも消える。

$$
A_0,\qquad (B_0-B_0^\circ)/(t-w),\qquad C_0+C_0^\circ .\tag{37}
$$

$t^i+w^i$ には $p_0=2,p_1=s,p_i=sp_{i-1}-dp_{i-2}$ を使い、代入して変換を検証する。$s$ 次数、$d$ 次数、全次数の組は次のとおりである。

$$
(29,50,54),\qquad (31,51,56),\qquad (37,58,67) .\tag{38}
$$

最高次係数が特殊化で消えても、有限共通根での評価がシルベスター行列の全行を消すので、二つの終結式は求める $d$ で消える。整数計算で次を得る。最大公約数は非零定数倍を除いて記す。

$$
\begin{gathered}
 U_1=\operatorname{Res}_s(A_1,B_1),\quad V_1=\operatorname{Res}_s(A_1,C_1),\quad
 (\deg U_1,\deg V_1)=(2301,2765),\\
 \gcd(U_1,V_1)\doteq d(d-1)^{134}(d-2)^{123}(d^2-3d+1)^{66} .
\end{gathered}\tag{39}
$$

$s$ 次数を $a,b$、全次数を $e,l$ とする。行列式の各項は第一式の係数を $b$ 個、第二式の係数を $a$ 個含む。列番号の総和から各行のずれを引くと、各係数の $s$ の指数の総和は $ab$ となる。よって $d$ 次数の上界は次のとおりである。

$$
N=be+al-ab,\qquad N_{U_1}=2399,\qquad N_{V_1}=2868 .\tag{40}
$$

rank132.py で整数節点 $7,\ldots,7+N$ の両入力の次数を確認して整数補間し、さらに $8+N$ で照合する。390次の最大公約数の全因子が (35) で除かれている。これで補題1を得る。

### 上位五係数の消去

**定理2の証明**　$\mathcal X$ 上に現れる $t,w$ を固定する。補題1により六つの多項式の張る空間は6次元である。その元に次の五つの一次条件を課す。

$$
[R^j]\,B(R)=0\qquad (j=5,6,7,8,9) .\tag{41}
$$

核の次元は1以上である。その非零元は四次以下で、求めるすべての $R$ で消える。したがって相異なる $R$ は高々4個である。個々の八次式の次数が低下してもこの議論は成立する。

[2, 定理3] により各 $R$ は高々一つの $z$ を与える。$x=1$ を取ると [3, (53)] による復元は次のとおりである。

$$
p=t,\qquad y=z,\qquad q=wz,\qquad u=\frac{a}{2tDJ},\qquad v=\frac{b}{2wDKz}.\tag{42}
$$

すべての分母は $\mathcal X$ 上で非零である。したがって固定した $t,w$ に対し、組 $(R,z)$ は高々一つの方向を与える。倍率ファイバーのスキーム長を相異なる倍率根の個数で置き換える操作はない。これで定理2を得る。

#### 別計算

(36)–(39) の検算として modular132.py で八次以下の三式を改めて構成した。小行列式をラプラス展開し、二つの有限体上で直接終結式を計算した。いずれも次数と (39) のモニック最大公約数の還元が一致した。

$$
p=1\,000\,003,\quad 998\,244\,353,\qquad
(\deg U_1,\deg V_1,\deg\gcd)=(2301,2765,390) .\tag{43}
$$

標数0での証明には (39) の整数計算全体を用いる。有限体上の結果は別途の検算である。

## 5　比を固定しない方向数の評価

**定理3.**　$h_1=0$ で長さ3の複素倍率ファイバーを持つ端点方向は高々734個である。鏡映軌道は高々367個で、該当する倍率ファイバーの長さの和は高々2,202である。

**証明**　座標 $(u,v,t,w,z)$ のトーラスで [2, (53)–(54)] の系を使う。同所の $d$ をここでは $d_0$ と書く。以下はこの系の記号を使う。

$$
\begin{aligned}
 a_0&=1+u^2+(1-2u)t,& b_0&=1+v^2+(1-2v)w,\\
 A&=(u^2-1)t^2+2u(1-u)t-1,& B&=(v^2-1)w^2+2v(1-v)w-1,\\
 M&=u^2t(2-tw)+v^2,& N&=v^2w(2-tw)+u^2,\\
 X&=u^2A+zM,& Y&=v^2zB+N,\\
 \Delta&=u^2-v^2z,& d_0&=2-t+z(2-w).
\end{aligned}\tag{44}
$$

$$
\begin{aligned}
 K'&=a_0-zb_0=0,\\
 h'&=A+z^2B+2z\big(u^2+v^2-(u+v)tw+t+w\big)=0,\\
 H'&=X+Y=0,\qquad T'=AN-zBM=0,\\
 P'&=a_0\Delta+d_0X=0 .
\end{aligned}\tag{45}
$$

[2, 第6節] により、$x=1$ とした各方向は $\Delta\ne0$ で (45) の相異なる孤立零点を与える。第4節により $t\ne w$ でもある。これら有限個の零点を中心に、$\Delta=0$ と $t=w$ の両方を避ける互いに素な小閉球を取れる。

[2, (58)] の族を使う。次の各多項式の台上で係数を独立に動かす。

$$
K',\quad h',\quad A,\quad B,\quad M,\quad N,\quad a_0,\quad d_0 .\tag{46}
$$

$\Delta$ を固定し、$X,Y,H',T',P'$ は (44)–(45) から作る。この族の5式の混合体積は860である [2, 第6節]。[4, 定理A、B] により、正次元の成分があってもトーラス内の孤立零点の重複度の和は860以下である。

### 二つの曲線上での摂動

最初に第二式だけを変える。使う二つの単項式はその台にあり、(46) の族にとどまる。選んだ閉球内の局所個数が保たれるよう、$\varepsilon\ne0$ を十分小さく取る。

$$
h'\longmapsto h'+\varepsilon\Theta,\qquad \Theta=1+v^2w^2z^2 .\tag{47}
$$

$i^2=-1$ のどちらの根 $i$ に対しても、次の曲線のトーラス内で定義される部分で元の5式は恒等的に消える。

$$
\begin{gathered}
 t=w=1,\qquad v=iu,\qquad Z=1+i-u,\qquad W=1+i+u,\\
 z=Z/W,\qquad W^2\Theta=W^2-u^2Z^2=:E_i .
\end{gathered}\tag{48}
$$

$(K',H',T',P')$ の $(v,t,w,z)$ によるヤコビ行列式を $J_c$ とする。代入すると次を得る。

$$
W^4J_c=4iu^8(u-1-i)(u-1+i)^2W^2\big(u^2+(i-1)u-2i\big)^2 .\tag{49}
$$

$u$ を固定し、共役との積でノルムを取る。一変数の最大公約数で $E$ の平方自由性と次の補助ノルムとの互いに素性を調べる。

$$
\begin{gathered}
 E=E_iE_{-i}=u^8-4u^7+6u^6-8u^5+21u^4+4u^3+8u+4,\\
 \gcd(E,E')=\gcd\big(E,\operatorname{Norm}(uZW(W\Delta)(W^4J_c))\big)=1 .
\end{gathered}\tag{50}
$$

したがって各四次式は $\Delta=0$ を避けるトーラス内の単根を4個与える。$J_c\ne0$ なので、変更しなかった4式は局所的にこの滑らかな曲線だけを切り出し、$u$ がその座標となる。残る式の制限は $\varepsilon E_i/W^2$ で、零点は単純である。摂動系の孤立単純零点が計8個得られた。

### 四つの直線と接ベクトル

$z$ を自由座標とする二組の直線を取る。表の各多項式の両根 $\xi$ を使う。各直線上で元の5式と $A,B,M,N$ は恒等的に消える。最終列は $\xi$ の二つの値にわたるノルムである。

$$
\begin{array}{c|c|c|c}
 &\text{modulus}&(u,v,t,w)&\operatorname{Norm}\Theta\\\hline
 {\rm I}&\xi^2+1&(1-\xi,1+\xi,1,1)&4z^4+1\\
 {\rm II}&\xi^2-\xi-1&(\xi,\xi,\xi,\xi)&z^4+7z^2+1
\end{array}\tag{51}
$$

各ノルムは平方自由なので各直線に $\Theta$ の単根が2個ある。先の8点とは重ならない。実際、直線上では $T'=AN-zBM$ の微分が消えるのに対し、先の8点では (49) の $J_c$ が非零である。

以下、微分の際は $z$ を固定する。列番号を0から始め、次を置く。

$$
\begin{gathered}
 y_*=(u,v,t,w),\quad \mathcal L=(K',H',P')^{\mathsf t},\quad
 U=\partial_{y_*}\mathcal L,\\
 V_j=(-1)^j\det U_{\widehat j},\qquad D_*=-V_3,\qquad UV=0 .
\end{gathered}\tag{52}
$$

$\widehat j$ は第 $j$ 列を除く操作を表す。(51) の両行で対応する二次式を法として計算し、$z$ の最大公約数を取る。

$$
\gcd\big(\operatorname{Norm}\Theta,\operatorname{Norm}(z\Delta D_*)\big)=1 .\tag{53}
$$

よって8点はトーラス内にあり $\Delta=0$ を避ける。各点の近傍で $w=w_0-D_*(z)s$ と置けば、$\mathcal L=0$ は $s,z$ を座標とする滑らかな曲面を定める。$D_*$ は直線上の値を使う。(52) と先頭3列の可逆性から $s=0$ で $\partial_s y_*=V$ となる。

### 横断方向の消失次数2と3

各直線に沿って、曲面上の $T'$ の $s$ に関する定数項と一次項は $z$ に関し恒等的に消える。$y_*$ での微分を $d^j$ と書き、$Q_2=d^2T'[V,V]$ と置く。第I組では次を得る。

$$
\gcd(\operatorname{Norm}\Theta,\operatorname{Norm} Q_2)=1 .\tag{54}
$$

第II組では $Q_2$ は $z$ に関し恒等的に消える。三次項を求めるため $Y_*=D_*\,\partial_s^2 y_*|_{s=0}$ と置く。$\mathcal L=0$ を2回微分すると正則な三元一次系が得られる。クラメルの公式で分母は $D_*$ により払える。

$$
(Y_*)_3=0,\qquad UY_*=-D_*\,d^2\mathcal L[V,V] .\tag{55}
$$

$dT'=0$ により $y_*$ の三階微分を含む項は消える。制限した関数の三階微分に $D_*$ を掛けたものは次を満たす。

$$
\begin{gathered}
 Q_3=D_*\,d^3T'[V,V,V]+3d^2T'[V,Y_*],\\
 \gcd(\operatorname{Norm}\Theta,\operatorname{Norm} Q_3)=1 .
\end{gathered}\tag{56}
$$

低次項は直線全体で消えている。各点の近傍で曲面上の $T'$ は $s^m$ と単元の積であり、第I組では $m=2$、第II組では $m=3$ となる。$s=0$ で残る式は $\varepsilon\Theta=0$ であり $z$ について単純なので、局所的に $z$ を消去できる。収束冪級数環を $\mathbb C\{s\}$ と書くと局所商は次のとおりである。

$$
\mathbb C\{s\}/(s^m),\qquad
 \text{total length on the four lines}=4\cdot2+4\cdot3=20 .\tag{57}
$$

(48)–(56) は perturb132.py で厳密な多項式演算により確認する。別計算の series132.py では $w-w_0$ を変数として、三次まで方程式を逐次解く。

### 全寄与を同時に保つ摂動

最初の摂動により、$t=w$ 上に $\Delta=0$ を避ける相異なる孤立点が16個得られた。重複度の和は次のとおりである。

$$
8\cdot1+4\cdot2+4\cdot3=28 .\tag{58}
$$

各点のまわりに互いに素な小閉球を取り、$\Delta=0$ と元の閉球をすべて避ける。ここで (46) の中でもう一度十分小さく摂動する。[2, (59)–(61)] により $\Delta=0$ 上に重複度込みで98個のトーラス内の孤立零点を確保できる。

実際、$z=u^2/v^2$ とした後の $K',h',X,Y$ の係数への射影はこの族で全射であり、一般の四式の解数は98である。[2, (61)] の変化は射影した系を保ちながら解で $AB\ne0$ とする。$d_0$ の定数項を動かし、そこで $a_0(A+B)+d_0AB\ne0$ とできる。これは [2, (60)] の局所イデアルを一致させる行列式である。$h'$ が独立に動くので、最初の摂動の任意に近くでこれらの選択が可能である。

両摂動で、それぞれの閉球の境界上における規格化写像はホモトピーで変化する。その写像度は内部の複素局所重複度の和である。$\mathbb C^5$ の開集合内のコンパクトな解析的部分集合は有限なので、正次元成分が境界と交わらず球内に残ることはない。同じ摂動系で、元の球には求める各方向につき少なくとも1、新しい球には合計28の寄与が保たれる。

$$
\#\{\text{required directions}\}\le 860-98-28=734 .\tag{59}
$$

[2, 第6節] により鏡映はこの分岐を保ち、固定方向はない。各軌道は2点からなり、各ファイバーは長さ3である。これで定理3を得る。

### 上界と未解決問題

**実根順序**　定理1は相異なる分割根が18個である配置の必要条件を記述する。残る73語は候補であり、複数の配置が同じ語を持つこともあり得る。最後の二重根を排除できるか、また (1) を満たす配置自体が存在するかは未解決である。

**複素ファイバー**　$h_1=0$ で長さ3の場合の方向数上界を比較する。最終列は [2, 定理3] の一意性による。

$$
\begin{array}{l|rrr}
\text{fixed ratios}&\text{none}&t,w&t,w,R\\\hline
\text{v3.130}&762&7&1\\
\text{v3.131}&762&6&1\\
\text{v3.132}&734&4&1
\end{array}\tag{60}
$$

鏡映軌道数と長さの和の新上界は $734/2=367$ と $3\cdot734=2202$ である。補助方程式は余分な解を持つ。この分岐で長さ3のファイバーを持つ方向が存在するかは未解決である。

#### 参考文献

1. Okino, K. (2026). Generative Structural Theory v3.123 — Seventeen Distinct Split Roots for Five Binary Forms of Degree Nine. SD Lab LLC. DOI 10.5281/zenodo.25530280

2. Okino, K. (2026). Generative Structural Theory v3.130 — Endpoint Directions and Real Root Spacing for Five Binary Forms of Degree Nine. SD Lab LLC. DOI 10.5281/zenodo.25560087

3. Okino, K. (2026). Generative Structural Theory v3.131 — Eighteen Distinct Split Roots for Five Binary Forms of Degree Nine. SD Lab LLC. DOI 10.5281/zenodo.25560112

4. Bernshtein, D. N. (1975). The number of roots of a system of equations. Functional Analysis and Its Applications, 9(3), 183–185. [https://doi.org/10.1007/BF01075595](https://doi.org/10.1007/BF01075595)
