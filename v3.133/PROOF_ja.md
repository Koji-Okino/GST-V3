# GST v3.133　確定版　和文証明

非実分割因子と五つの二元九次形式の端点方向数

沖野 浩二（Koji Okino）　SD Lab LLC　2026年12月24日

DOI 10.5281/zenodo.25560155　ORCID 0009-0003-9273-9813

### 要旨

零形式を含む相異なる五つの実二元九次形式の最大公約数を1とし、三つずつから作る十個のヴァンデルモンド積の最大公約数の次数を18より大きいとする。小ブロックが $\{1,2\}$ の二次分割因子は非実共役根を持つ。二重根が一つの場合、互いに負の逆数となる二座標の比較により、選んだ代表での符号付き順序を73語から52語へ、鏡映で高々46類へ絞る。

複素倍率ファイバーが長さ3で補助多項式が定数となる分岐では、$t=p/x,w=q/y$ を固定したときの端点方向数は高々2である。無固定の上界は734から606へ下がる。摂動後に有理曲線から8、両側の座標境界から各60の交点重複度を得る。非被約ファイバーも含む。実現可能性は未解決である。

## 1　どの分割因子が必ず非実となるか

要旨の五つの形式を $F_1,\ldots,F_5$ と書く。次数の仮定は次の通りである。

$$
\deg\gcd_{i<j<k}\big((F_i-F_j)(F_i-F_k)(F_j-F_k)\big)>18.\tag{1}
$$

二つの単元分割が小ブロック $\{1,2\}$ の因子を特徴づける。奇数重複度の順序から実単根は排除できるが、二重根はそこに現れない。一方の座標で単根を極とし、他方で仮定した二重根を極として排除する。

第3節から第5節までの複素側の議論は同じ分割次数を使う。実標点の順序は仮定しない。

### 分割次数と対称性

[2, 第1節] の互いに素な分割因子を用いる。因子 $C$ の各根では、各ブロック内の形式の差は少なくともその根の重複度まで消える。二つのブロックの値は異なる。数字の並びで小ブロック $B_C$ を記す。

$$
\begin{array}{c|cccccccccccc}
C&A&B&F&G&H&I&J&K&L&M&N&O\\\hline
B_C&1&2&12&13&14&15&23&24&25&34&35&45\\
\deg C&1&1&2&1&2&2&2&1&2&1&2&2
\end{array}\tag{2}
$$

**定理1.** 二次分割因子 $F$ は非実共役根を持つ。二重根がちょうど一つなら、選んだ代表では符号付き順序が高々52語、鏡映で高々46類となる。この場合に相異なる実標点が10個なら、二重根を持つ小ブロックはラベル5を含む。

**証明.** 連続した持ち上げの半回転を読む。小ブロックの値が大きければ大文字、小さければ小文字とする。次の半回転では全符号が逆になる。奇数重複度の実標点の48順序には14代表がある [1, 第7節および軌道表]。大文字・小文字を問わず、いずれにも $F$ はない。

式(2)を保つ置換は単元分割のラベル集合 $\{1,2\}$ を保つ。実際には恒等置換と $(12)(34)$ だけである。読みの反転と持ち上げの変更でも欠字は変わらない。従って $F$ は実単根を持たない。

[4, 定理1] より二重根を持つ分割因子は高々一つである。二重根があればその点も一度だけ記し、[5, 式(28)] の73語から出発する。この語にない二次因子は非実共役対であり、以下これを隠れた対と呼ぶ。

$F$ の非実共役対を確定するには二重根の場合だけが残る。[5] で該当する三語のそれぞれに対し、以下で整数恒等式を与える。

## 2　二つのアフィン座標の比較

和が零で最初の非零成分が正の原始ベクトル $v\in\{-2,-1,0,1,2\}^5$ を165本用いる。[5, 式(3)] に従う。

$$
P_v=\sum_{i=1}^5 v_iF_i,\qquad b_C=\sum_{i\in B_C}v_i,\qquad
 e=9-\sum_{b_C=0}\deg C .\tag{3}
$$

$b_C=0$ のとき $C$ を行 $v$ に対して不可視と呼ぶ。不可視の各因子は所定の重複度で $P_v$ を割る。可視標点での値は、小ブロックから他方を引いた差の $b_C$ 倍である。$b_A=b_B=b_G=b_K=0$ なら $v=0$ になるので、可視の一次標点が存在する。

語の位置を0から数え、相異なる $p,q$ を取る。二重根二つの場合の [2, 式(28)] と同様に、順序を保ち $p$ を無限遠、$q$ を零とする座標 $X$ と $Y=-1/X$ を用いる。ここでは片方または両方の極を単根にできる。

一方の座標を引き続き $X$ と書き、$b=b_{C_p}$ とする。九次係数の二ブロック間の差を小ブロックを先にして $c_9\ne0$ と置く。

$$
\begin{aligned}
 P_v/c_9&=bX^9-W_vX^8+\cdots,\\
 W_v&=\sum_{i=1}^4 v_iW_i,\qquad
 W_i=-[X^8](F_i-F_5)/c_9 .
\end{aligned}\tag{4}
$$

$\sum v_i=0$ なので四変数は全行に共通である。二重極なら八次係数も各ブロック内で一致する。対応する差を $c_8$ とすると一変数で足りる [5, 式(5)]。

$$
W_v=bS,\qquad S=-c_8/c_9\qquad(\text{double pole}).\tag{5}
$$

単根極では各ブロック内で一致を求められるのは九次係数だけである。ここで四つの $W_i$ を一つの $S$ で代用すると、根拠のない一階微分条件が入る。両座標の係数変数は別々に取る。

### 極で切った語の符号

$p$ の直後から読み、語頭をまたぐときに大文字と小文字を入れ替える。この列の有限標点の符号を $\eta_i$、元の極の符号を $\eta_p^0$ とする。この読みと整合する持ち上げでは正の無限遠が $p$ からの半回転の終点なので $\operatorname{sgn}c_9=-\eta_p^0$ である。他の極でも独立に同様の選択をする。

有限の不可視因子をモニックにして掛けたものを $D_v$ とする。二次因子の単根が不可視の極なら、もう一根も有限積に含める。$x_i$ より右の不可視実根を重複度込みで $r_i$ 個と数える。隠れたモニック二次因子は実直線上で正なので、有限の可視標点では次式を得る。

$$
\sigma_i=\operatorname{sgn}\frac{P_v(x_i)}{c_9D_v(x_i)}
 =-\eta_i\eta_p^0\operatorname{sgn}(b_{C_i})(-1)^{r_i}.\tag{6}
$$

**不可視の単根極.** $b=0$ かつ $\deg D_v=8-e$ である。商 $P_v/(c_9D_v)$ の次数は高々 $e$。有限可視標点の $\sigma_i$ の列が空でなく符号変化が $e$ 回なら、全 $e$ 根が有界な開区間に強制される。商はちょうど $e$ 次で最高次係数は $-W_v$ である。よって次が必要となる。

$$
-\sigma_{\rm last} W_v>0 .\tag{7}
$$

$e=0$ も含む。不可視の二重極では次の係数が必要になるので、この条件を課さない。

**可視の極.** $b\ne0$ なら $P_v/(bc_9D_v)$ はモニック $e$ 次となる。$D_v$ の根和を $T_v$ とし、隠れた対は二根の和で加える。残余根の和は次である。

$$
z_v=W_v/b-T_v,\qquad Z_v=|b|z_v=\operatorname{sgn}(b) W_v-|b|T_v .\tag{8}
$$

### 両座標の根和

極が可視なら有限の列 $\sigma_i\operatorname{sgn}b$ の両端に $(-1)^e,1$ を付ける。符号変化ごとに開区間内に一根が必要となる。変化が $e$ 回なら各区間に単根が一つあり、不可視標点との一致は許す。$e>0$ とし、強制区間を $(l_j,r_j)$ と書く。下界・上界の各々は、その側の端点がすべて有限のときだけ用いる。$e=0$ なら $Z_v=0$ とする。

$$
Z_v-|b|\sum_j l_j>0,\qquad |b|\sum_j r_j-Z_v>0 .\tag{9}
$$

隣接標点の座標差が正という条件も加える。$X$ 側と $Y$ 側の狭義一次不等式をすべての組で掛ける。各座標の一次等式には $X_q=0,Y_p=0$ もそれぞれ含め、反対側の各変数を掛ける。

$p$ の後で両座標とも有限となる最初の標点の積 $X_iY_i$ を $C_0$ と書く。共通有限標点の各積は $-1$ である。$X$ 座標で $\xi,\bar\xi$ となる隠れた対の両座標における根和を $s_X,s_Y$ とすると以下を得る。

$$
\begin{gathered}
 X_iY_i=C_0<0\quad(i\ne p,q),\\
 4C_0<s_Xs_Y=-4(\operatorname{Re}\xi)^2/|\xi|^2\le0 .
\end{gathered}\tag{10}
$$

両極で可視の行では、残余因子の同じ根を両座標で読む。一次なら $z_X z_Y=C_0$。二次で $X$ の根を $\rho_1,\rho_2$ とすれば、零も無限遠も根ではない。従って次式が成立する。

$$
z_X z_Y=-\frac{(\rho_1+\rho_2)^2}{\rho_1\rho_2}.\tag{11}
$$

$z_X,z_Y$ は同じ行 $v$ の根和を示す。どちらの座標でも行多項式の非零スカラー倍は根和に影響しない。不可視因子全体による除算と射影座標変換はスカラー倍を除き可換なので、この積の式が使える。

### 二次残余の三つの判定

$q$ が可視なので強制区間の内部に零はない。二根とも強制されれば各根の符号が決まる。符号変化がなければ可視標点 $X_q=0$ でモニック残余が正であり、$\rho_1\rho_2>0$ である。次を課す。

$$
\begin{array}{l|l}
 \text{forced gaps}&\text{condition}\\\hline
 \text{two on the same side of zero}&z_X z_Y<4C_0\\
 \text{one on each side}&z_X z_Y\ge0\\
 \text{none}&z_X z_Y\le0
\end{array}\tag{12}
$$

第一行では $(\rho_1-\rho_2)^2>0$ なので狭義である。第三行では実根と非実共役根を区別する必要がない。いずれも尺度付きの根和により、正の分母 $\lvert b\rvert$ だけを払う。

### 整数証明書の読み方

双線形条件を $D_i>0,E_j=0,N_k\ge0$ と書く。次表の各語について次の整数を添付した。

$$
\begin{gathered}
 \sum_i a_i D_i+\sum_j b_j E_j+\sum_k c_k N_k\equiv0,\\
 a_i,c_k\ge0,\qquad \sum_i a_i>0 .
\end{gathered}\tag{13}
$$

恒等式の全係数を検査する。実現があれば左辺は正となり矛盾する。等式の重みの符号には制限がない。

bilinear133.py と second133.py はそれぞれ疎な積と密な行列を用いる。後者は位置 $i$ に射影的持ち上げ $(1,i)$ を置いて符号を再計算する。この配置は巡回順と符号だけに使い、恒等式の変数は形式的に保つ。

### 最初の証明書で使う符号

式(14)の最初の語で $G$ を無限遠、$F$ を零に置く。$v=(0,0,0,1,-1)$ では極が不可視で $e=0$ である。有限列は $\mathrm{k\,b\,M\,f\,a}$ であり、最後の可視標点 $M$ の右には二重根を二度数えて三つの不可視実根がある。従って $\sigma_M=1$ で、式(7)は $-W_4>0$ を与える。

### 排除された21語

$Q$ は二重根を持つ因子、$p,q$ は0から数えた位置である。末列は非零整数重みの個数を示す。

$$
\begin{array}{r|l|c|rr|r}
\text{seed}&\text{order}&Q&p&q&\text{weights}\\\hline
2&\mathtt{AGkbMf}&F&1&5&142\\
2&\mathtt{AGkbfM}&F&2&4&137\\
4&\mathtt{AGkIIbfM}&F&2&6&178\\\hline
22&\mathtt{AllGNkIIbM}&N&5&4&237\\
22&\mathtt{AllGkIINbM}&N&4&7&218\\
22&\mathtt{AllGokIIbM}&O&3&4&225\\
22&\mathtt{AollGkIIbM}&O&4&1&213\\
23&\mathtt{AollGkNNbM}&O&4&1&210\\
39&\mathtt{AmBinnKgOO}&I&5&3&152\\
39&\mathtt{AmBnnKgOOL}&L&5&9&218\\\hline
6&\mathtt{AGkNNIbllM}&I&1&3&238\\
6&\mathtt{AGkNNblolM}&O&2&3&258\\
13&\mathtt{AIbMiKgOOL}&L&5&6&275\\
23&\mathtt{AllGkNNIbM}&I&3&4&276\\
39&\mathtt{AjmBnnKgOO}&J&6&7&290\\
39&\mathtt{AmBnHnKgOO}&H&6&7&290\\
39&\mathtt{AmBnnKgOjO}&J&5&6&289\\
39&\mathtt{AmhBnnKgOO}&H&6&7&290\\\hline
11&\mathtt{AINblGkImL}&N&2&5&115\\
16&\mathtt{AIkGlbImLO}&O&2&9&138\\
16&\mathtt{AIkGlbNImL}&N&3&6&129
\end{array}\tag{14}
$$

狭義条件、等式、非狭義条件の非零重みは順に2039個、2474個、5個で合計4518個となる。最初の三行で $F$ の二重根候補は尽きる。実単根も排除済みなので、二重根の有無を問わず $F$ は非実共役根を持つ。

### 残存する符号付き順序

大文字と小文字を同一視して一度だけ現れる二次因子が二重根を持つ。左端の番号は [1] に従う。

$$
\begin{array}{r|l}
\text{seed}&\text{orders}\\\hline
1&\mathtt{AGNkbllM}\quad \mathtt{AGkIbllM}\quad \mathtt{AGkNbllM}\quad \mathtt{AGkblolM}\\
&\mathtt{AGokbllM}\quad \mathtt{AoGkbllM}\\
2&\mathtt{AGNkbM}\quad \mathtt{AGkIbM}\quad \mathtt{AGkNbM}\quad \mathtt{AGkbHM}\\
&\mathtt{AGkbMJ}\quad \mathtt{AGkbMi}\quad \mathtt{AGkbMl}\quad \mathtt{AGkbiM}\\
&\mathtt{AGkblM}\quad \mathtt{AGokbM}\quad \mathtt{AlGkbM}\quad \mathtt{AoGkbM}\\
4&\mathtt{AGNkIIbM}\quad \mathtt{AGkIINbM}\quad \mathtt{AGkIIbMJ}\quad \mathtt{AGkIIblM}\\
&\mathtt{AGkNIIbM}\quad \mathtt{AGokIIbM}\quad \mathtt{AlGkIIbM}\quad \mathtt{AoGkIIbM}\\
5&\mathtt{AGNkImBi}\quad \mathtt{AGkImBiJ}\quad \mathtt{AGkImBil}\quad \mathtt{AGkImBni}\\
&\mathtt{AGkNImBi}\quad \mathtt{AGokImBi}\quad \mathtt{AlGkImBi}\quad \mathtt{AoGkImBi}\\
7&\mathtt{AGkNNIbM}\quad \mathtt{AGkNNbHM}\quad \mathtt{AGkNNbMJ}\quad \mathtt{AGkNNblM}\\
&\mathtt{AGkNhNbM}\quad \mathtt{AGokNNbM}\quad \mathtt{AlGkNNbM}\quad \mathtt{AoGkNNbM}\\
8&\mathtt{AGNNkIbM}\quad \mathtt{AGNNkbMi}\quad \mathtt{AGNNkbMl}\quad \mathtt{AGNNkblM}\\
&\mathtt{AGNNokbM}\quad \mathtt{AlGNNkbM}\\
10&\mathtt{AGNookIIbM}\quad \mathtt{AGookIIblM}\quad \mathtt{AlGookIIbM}\\
13&\mathtt{AINbMiKgOO}
\end{array}\tag{15}
$$

$B$ から逆に読み、継ぎ目で大小を反転する。ラベルに $(12)(34)$ を施し、大文字の $A$ から始まる持ち上げを選ぶ。代表2の12語が重ならない6対になるため高々 $52-6=46$ 類となる。実標点数と二重根を持つ因子による内訳は次の通りである。

$$
\begin{array}{c|rrrrrrr|r}
 &F&H&I&J&L&N&O&\text{total}\\\hline
 6&0&1&3&1&3&2&2&12\\
 8&0&2&4&3&9&8&10&36\\
 10&0&0&0&0&2&2&0&4\\\hline
 &0&3&7&4&14&12&12&52
\end{array}\tag{16}
$$

10標点の場合、選んだ代表では $L,N$ のみが残る。いずれの小ブロックも5を含み、5は分割次数を保つ置換で固定される。以上で定理1を得た。

## 3　二比を固定した端点方向数

ここからは [3, 第3〜6節] の倍率構成を複素数体上で扱う。記号は複素側のものに切り替える。方向は $(u,v,[x:p:y:q])$ であり、倍率 $\rho\ne0$ における端点値 $(I(0),L(0),L(1),I(1))$ は $\rho(x,p,y,q)$ である。補助多項式が定数、すなわち $h_1=0$ で、スキームとして長さ3のファイバーを考える。

$$
t=p/x,\qquad w=q/y,\qquad R=v^2/u^2,\qquad z=y/x.\tag{17}
$$

**定理2.** $t,w$ を固定すると、以下の $\mathcal X$ 上の組 $(R,z)$ は高々二つである。従ってこの二比を持つ対象ファイバーの端点方向数は高々2であり、非被約の場合を含む。

必要な方程式系 [5, 式(30)〜(33)] は $z$ に関する四つの二次式からなる。

$$
\begin{gathered}
T=t-1,\quad W=w-1,\quad J=T^2,\quad K=W^2,\quad q_*=tw-2,\\
m=tw-1,\qquad n=(tw)^2-3tw+1,\\
P=R+t(2-tw),\quad Q=1+Rw(2-tw),\quad D=P+RQ,\quad S=Q+Pz .
\end{gathered}\tag{18}
$$

$$
\begin{gathered}
C=PQ(2-t+z(2-w)),\\
U=C+tTD-PS,\qquad V=C+wWDz-QS,\\
a=(1+t)JD+U-JC,\qquad b=(1+w)KDz+V-KC .
\end{gathered}\tag{19}
$$

$$
\begin{aligned}
F&=a^2-4t^2DJU,\qquad G=b^2-4w^2DKzV,\\
H&=KzRU-JV,\\
L&=-JKS(P+Qz)+2KzU+2JV-wKza-tJb+2(t+w)zJKD .
\end{aligned}\tag{20}
$$

$$
\mathcal X=\{(t,w,R,z)\in\mathbb C^4:F=G=H=L=0,\ \ twRPQTWmnDz\ne0\}.\tag{21}
$$

### 九つの係数行

必要な方向はすべて $\mathcal X$ に写る。ここで [3, 定理3] により $tw\ne2$、[4, 定理2] により $t^2\ne w^2$ である。$1,z,z^2$ の三つの係数行の行列式を角括弧で表す。次は整除である [5, 式(34)]。

$$
f=\frac{[F,H,L]}{PJKm^2T},\qquad g=\frac{[G,H,L]}{QJKm^2W},\qquad
 h_*=\frac{\operatorname{Res}_z(H,L)}{mPQJ^2K^2}.\tag{22}
$$

いずれも $R$ について高々八次である。共通の核ベクトル $(1,z,z^2)^{\mathsf t}$ と $H,L$ の共通根により、必要な点では三式とも消える。以下の開条件を課す。

$$
s=t+w,\quad d=tw,\quad twTW(t-w)(d-1)(d-2)(d^2-3d+1)\ne0 .\tag{23}
$$

**補題1.** この開条件のもと、列 $1,R,\ldots,R^{10}$ に関する次の九行の階数は9である。

$$
f,Rf,R^2 f,\quad g,Rg,R^2g,\quad h_*,Rh_*,R^2h_* .\tag{24}
$$

**証明.** 階数が8以下と仮定する。$t,w$ の交換は八次式の九つの係数を反転し、$f,g$ を交換し、反転後の $h_*$ を固定する [3, 式(44)]。十一列で見ると、ずらし幅 $i$ は $2-i$ に変わる。従って両方の順序対ですべての最大小行列式が消える。

三つの小行列式を使う。二つで積 $d$ を有限候補に限定し、三つ目で例外の九次因子を排除する。

### 最大小行列式から二つの終結式へ

列を0から数え、表にある二列を削除する。$t,w,T,W,m,q_*,n$ の順に表示した指数で割り、整数係数の原始部分を取る。すべて整除であり、除数は対象の開集合で単元となる。

$$
\begin{array}{c|c|c|c}
 &\text{deleted}&\text{exponents}&(\deg_t,\deg_w)\\\hline
 A_0&4,5&(2,2,5,5,1,2,8)&(80,81)\\
 B_0&3,4&(2,2,5,5,1,2,8)&(79,83)\\
 C_0&5,10&(2,0,5,3,1,1,8)&(89,88)
\end{array}\tag{25}
$$

$Y^\circ(t,w)=Y(w,t)$ とする。以下の原始部分を対称座標 $s,d$ で表し、順に $\mathcal A,\mathcal B,\mathcal C,\mathcal E$ と呼ぶ。$t\ne w$ なので全式が消える。

$$
\frac{A_0-A_0^\circ}{t-w},\quad A_0+A_0^\circ,\quad
 \frac{B_0-B_0^\circ}{t-w},\quad \frac{C_0-C_0^\circ}{t-w}.\tag{26}
$$

$t^i+w^i$ は $p_0=2,p_1=s,p_i=sp_{i-1}-dp_{i-2}$ により計算し、再代入で変換を確認する。$s$ 次数、$d$ 次数、全次数は順に次の通りである。

$$
(44,73,80),\quad (45,74,81),\quad (46,73,82),\quad (46,80,88).\tag{27}
$$

次の二つの一変数多項式は $d$ で消える。特殊化で $s$ 次数が下がっても、共通の有限根の冪を並べたベクトルがシルヴェスター行列の各行を消すからである。

$$
U_1=\operatorname{Res}_s(\mathcal A,\mathcal B),\qquad
 V_1=\operatorname{Res}_s(\mathcal A,\mathcal C).\tag{28}
$$

### 整数上の計算

$s$ 次数を $a,b$、全次数を $e,l$ とする。シルヴェスター行列式の各項は第一式から $b$ 個、第二式から $a$ 個の係数を取る。全列の添字の和から各行のずらし幅を引くと、選んだ $s$ の添字の総和は $ab$ になる。従って $d$ 次数の上界は $be+al-ab$ である。

$$
\begin{array}{c|rr}
 &U_1&V_1\\\hline
 \text{degree bound }N&5184&5264\\
 \text{degree attained}&4965&5096
\end{array}\tag{29}
$$

$d=7,\ldots,7+N$ で rank133.py は両入力の $s$ 次数を確認し、整数終結式を計算して厳密に補間する。さらに $8+N$ で検算する。最大公約数の表示に次を用いる。

$$
\begin{gathered}
 r=(d-3)(d^2-d-1)(2d^3-6d^2+4d-1),\\
 k=2d-3,\qquad l=d^2-d+1,\\
 \begin{aligned}
 J_9={}&16d^9-288d^8+2164d^7-8888d^6+21860d^5\\
 &-33128d^4+30620d^3-16369d^2+4421d-421 .
 \end{aligned}
\end{gathered}\tag{30}
$$

非零有理数倍を除いて、1116次の最大公約数は次の通りである。

$$
\gcd(U_1,V_1)\doteq d^{17}(d-1)^{401}(d-2)^{198}n^{228}(d-4)r k^2 l^4 J_9^3 .\tag{31}
$$

検証器は積の恒等式を直接確かめ、既約性を必要としない。開条件のもとで消失し得る因子を三群に分ける。

$$
D_1=d-4,\qquad D_2=rkl,\qquad D_3=J_9 .\tag{32}
$$

### 例外三群の排除

$i=1,2$ について $D_i(d)=0$ とする。$\kappa_1=4,\kappa_2=d+1$ と置く。$Y=\mathcal A,\mathcal B$ に対し整除により次の第一の関係を確認する。候補点では $Y_i$ も消えなければならない。

$$
D_i\mid Y(\kappa_i,d),\qquad Y_i=\frac{Y(s,d)-Y(\kappa_i,d)}{s-\kappa_i}.\tag{33}
$$

実際、$s=d=4$ なら $t=w=2$ となり、$s=d+1$ なら $TW=0$ となる。いずれも開条件に反するため、対応する点で割ってよい。

表の各組について $W_i=\operatorname{Res}_s(X,Y)$ とする。素数 $p_0=1\,000\,003$ による還元で先頭の三つの次数は保たれる。上線を還元の記号とし、四番目の次数は還元後の終結式についてのみ記す。

$$
\begin{array}{c|c|rrr|r|c}
 i&(X,Y)&\deg D_i&\deg_s X&\deg_s Y&\deg_d\overline W_i&\gcd(\overline D_i,\overline W_i)\\\hline
 1&(\mathcal A_1,\mathcal B_1)&1&43&44&4856&1\\
 2&(\mathcal A_2,\mathcal B_2)&9&43&44&4827&1\\
 3&(\mathcal A,\mathcal E)&9&44&46&5376&1
\end{array}\tag{34}
$$

$s$ 次数が保たれるので、シルヴェスター行列式の還元は還元後の終結式に一致する。$D_i,W_i$ に共通複素根があれば、ガウスの補題により正次数の原始整数共通因子がある。$D_i$ の最高次係数が還元で消えないため、その因子も正次数を保つ。これは末列に反する。

以上で各群の標数0での互いに素性が示され、九行は一次独立である。補題1の証明を終える。

### 上位八係数の消去

**定理2の証明.** $\mathcal X$ に現れる $t,w$ を固定する。式(24)の張る九次元空間で次の八つの斉次条件を課す。

$$
[R^j]B_*(R)=0\qquad (j=3,4,\ldots,10).\tag{35}
$$

核の次元は少なくとも1である。非零元は高々二次で、必要なすべての $R$ で消える。個々の八次式の次数が下がっても相異なる値は高々二つである。

[3, 定理3] より各 $R$ に対する $z$ は高々一つである。$x=1$ とすれば [4, 式(53)] による復元は次の通りとなる。

$$
p=t,\qquad y=z,\qquad q=wz,\qquad u=\frac{a}{2tDJ},\qquad v=\frac{b}{2wDKz}.\tag{36}
$$

$\mathcal X$ では分母はすべて非零である。各組 $(R,z)$ に対し方向は高々一つに定まる。三つの異なる倍率値で長さ3を実現することは仮定していない。以上で定理2を得た。

### 有限体上での別計算

modular133.py は四つの二次式から出発し、外積で八次式を作り、余因子展開で小行列式を求め、三角消去で対称式に直す。二素数で直接終結式を求めた結果、モニック最大公約数と三群の互いに素性が再現された。

$$
\begin{gathered}
 p_0=1\,000\,003,\quad p_1=998\,244\,353,\\
 (\deg\overline U_1,\deg\overline V_1,\deg\gcd)=(4965,5096,1116).
\end{gathered}\tag{37}
$$

## 4　比を固定しない方向数

**定理3.** $h_1=0$ かつ長さ3の倍率ファイバーを持つ複素端点方向は高々606個である。鏡映軌道は高々303、該当するファイバーの長さの和は高々1818である。

**証明.** 座標 $(u,v,t,w,z)$ のトーラスに戻る。第4節と第5節では [3, 式(53)〜(54)] の系を [5, 式(44)〜(45)] の記号で記す。

$$
\begin{aligned}
 a_0&=1+u^2+(1-2u)t,& b_0&=1+v^2+(1-2v)w,\\
 A&=(u^2-1)t^2+2u(1-u)t-1,& B&=(v^2-1)w^2+2v(1-v)w-1,\\
 M&=u^2t(2-tw)+v^2,& N&=v^2w(2-tw)+u^2,\\
 X&=u^2A+zM,& Y&=v^2zB+N,\\
 \Delta&=u^2-v^2z,& d_0&=2-t+z(2-w).
\end{aligned}\tag{38}
$$

$$
\begin{aligned}
 K'&=a_0-zb_0=0,\\
 h'&=A+z^2B+2z\big(u^2+v^2-(u+v)tw+t+w\big)=0,\\
 H'&=X+Y=0,\qquad T'=AN-zBM=0,\\
 P'&=a_0\Delta+d_0X=0 .
\end{aligned}\tag{39}
$$

[3, 第6節] より $x=1$ とした必要方向は互いに異なる $\Delta\ne0$ の孤立零点を与える。[4, 定理2] により $t\ne w$ でもある。これらの零点の周りに両方の超曲面を避け、他の零点を含まない互いに交わらない小閉球を取る。

[3, 式(58)] の族では次の八式の台上の係数を独立に動かす。$\Delta$ は固定し、$X,Y,H',T',P'$ を上式のように再構成する。

$$
K',\quad h',\quad A,\quad B,\quad M,\quad N,\quad a_0,\quad d_0 .\tag{40}
$$

ここで解を数える系は必要方向以外の解も含む。共通の摂動系で、選んだどの球にも入らない解を特定し、その重複度を混合体積から引く。

### 第一摂動と動く四次方程式

この族で五式の台の混合体積は860である [3, 第6節]。Bernshtein [6, 定理AおよびB] により、他の成分があってもトーラス内の孤立零点の重複度の和は高々860となる。

[5, 式(47)] と同じ第一摂動を用いる。両単項式は $h'$ の台に含まれる。以下、$\varepsilon$ は十分小さい非零の数とする。

$$
h'\longmapsto h'+\varepsilon\Theta,\qquad \Theta=1+v^2w^2z^2 .\tag{41}
$$

[5, 式(48)〜(58)] の二曲線と四直線から、$t=w$ かつ $\Delta\ne0$ の孤立点16個、合計長 $8+8+12=28$ を得る。代入によりすべて $M=0$ である。次の曲線上では変更しない四式 $\mathcal G=(K',H',T',P')^{\mathsf t}$ が消える。

$$
\gamma(u)=\big(u,(u-2)/(u-1),1,1,(u-1)^2\big),\qquad \Delta=4(u-1).\tag{42}
$$

$$
\begin{aligned}
 h'&=p=u^4-2u^3+2u^2-4u+4,\\
 \Theta&=q=1+(u-1)^2(u-2)^2,\qquad M=N=p/(u-1)^2,\\
 \operatorname{disc}p&=2304,\qquad \operatorname{Res}_u(p,q)=925 .
\end{aligned}\tag{43}
$$

$p+\varepsilon q$ の四根は単純である。固定した値が根になるパラメータは高々一つなので、あらかじめ指定した有限集合は十分小さい非零の $\varepsilon$ で避けられる。$0,1,2$ と $p$ の根を除く。四点はいずれもトーラス内にあり、$M\ne0,\Delta\ne0$ である。

**分離.** 極限点は前版の曲線に属し得る。$M\ne0$ による分離を使うのは $\varepsilon\ne0$ を取った後であり、極限での分離は不要である。

### 有理曲線上の局所重複度

元の五変数で $\mathcal G$ を微分してから $\gamma$ へ代入した行列を $J$ とする。最初の三行と $u,v,w$ 列による小行列式は $-16(u-1)p$ となる。左核を下記の $L$ が、右核を $\gamma'$ と $W$ が張る。

$$
\begin{aligned}
 L&=((u-2)^2,-(u-1)^2,0,1)^{\mathsf t},\\
 W&=(u^2-1,3-2u,2(u-1),-2(u-1),0)^{\mathsf t},\\
 L^{\mathsf t}J&=0,\qquad J\gamma'=JW=0 .
\end{aligned}\tag{44}
$$

実際、小行列式は非零であり、右側の二ベクトルは $t$ 成分を見れば独立である。ヘッセ行列の重みを取るときには $L$ をその点で固定する。直接代入すると次を得る。

$$
\begin{gathered}
 Q=\sum_{j=1}^4 L_j\,\operatorname{Hess}(\mathcal G_j),\qquad
 Q[\gamma',\gamma']=Q[\gamma',W]=0,\\
 Q[W,W]=16(u-1)^2(u^2-2u+2)(u^2+2u-4)\ne0 .
\end{gathered}\tag{45}
$$

末尾の非消失には前述の有限集合の回避を用いた。四次式の根が単純なので $h'+\varepsilon\Theta$ の $\gamma'$ 方向微分は非零である。従って $K'=H'=T'=h'+\varepsilon\Theta=0$ は局所的に滑らかな曲線を定める。適当な $c$ に対し速度が $W+c\gamma'$ となるように局所変数を選ぶ。

この曲線上で $P'$ の一階微分は零である。$L^{\mathsf t}J=0$ により加速度項が消え、$L_4=1$ なので二階微分は $Q[W,W]$ となる。従って位数はちょうど2で四点の寄与は8である。check133.py が有理数上で恒等式を検査する。

同じことを局所環でいえば、正則な四式を解いた後の最後の局所方程式は、曲線の局所変数 $s$ の二乗と単元の積である。従って局所代数の基底は $1,s$ となる。

## 5　座標境界からトーラスに入る解

$z=0$ と $z=\infty$ の近くで、それぞれ重複度の和 60 を追加する。トーラスで数えるのは、十分小さい非零の $\varepsilon$ を固定したときの $z\ne0$ の解に限る。次を置く。

$$
C=u^2+v^2-(u+v)tw+t+w,\qquad V=u^2\alpha+M,
 \qquad \lambda=\alpha+2C+zB.\tag{46}
$$

変数順を $(u,v,t,w,\alpha,\eta,z)$ として六式を課す。

$$
\begin{aligned}
 \mathcal F=\big(&K',\ A-z\alpha,\ N-z\eta,\ z\alpha\eta-BM,\\
 &b_0\Delta+d_0 V,\ V+v^2B+\eta\big)=0 .
\end{aligned}\tag{47}
$$

$z\ne0$ では $\alpha,\eta$ を消去すると末尾の三成分は $T'/z,(P'-K'\Delta)/z,H'/z$ となり、$K',T',P',H'$ の四式に戻る。摂動した残りの式は

$$
z\lambda+\varepsilon\Theta=0.\tag{48}
$$

$z=0$ ではまず次を課す。

$$
a_0=A=N=BM=0 .\tag{49}
$$

$uvtw\ne0$ の点だけを用いる。$u(2-t)\ne0$ なら $\mathcal F$ の末尾二式から $\alpha,\eta$ がこの順に決まる。従って最初の四式が $u,t,v,w$ について正則な解を持てば、その近くで $\mathcal F=0$ は $z$ を局所変数とする滑らかな曲線を定める。この曲線に沿って $\Theta(0)=1$ である。$z\lambda$ の零点の位数を $k$ とすると、一変数の偏角原理により十分小さい非零の $\varepsilon$ に対し近傍に重複度込みで $k$ 個の解がある。いずれも $z\ne0$ であり、$\Delta(0)=u^2\ne0$ なので $\Delta=0$ も避ける。

### 一次の寄与を数える

$a_0=0$ から $t=(1+u^2)/(2u-1)$ を得る。代入すると

$$
(2u-1)^2 A=(u^2-2u+2)(u^2-u-1)(u^2-u+1).\tag{50}
$$

六根は単純で、いずれも $u t (2-t)(2u-1)\ne0$ を満たす。各根に対して次を置く。

$$
\begin{gathered}
 \delta=w(2-tw),\quad n=-u^2,\quad G=t\delta(2-tw)-1,\\
 L=(2-t)(2u^2 C-M)-u^2 b_0.
\end{gathered}\tag{51}
$$

$\delta\ne0$ とする。$N=0$ は $v^2=n/\delta$ と同値で、このとき $\delta M=u^2 G$ である。$z=0$ かつ $\mathcal F=0$ では $L=(2-t)u^2\lambda$ である。$\delta B,\delta L$ を $v^2=n/\delta$ で簡約して、それぞれ $j_0+j_1v,\ell_0+\ell_1v$ と書く。係数は $w$ の多項式で $j_1=2w\delta$ である。次を定める。

$$
R_b=\frac{j_0^2-4nw^2\delta}{w^2},\quad
 J_b=\delta\ell_0^2-n\ell_1^2,\quad
 I_b=j_1\ell_0-j_0\ell_1.\tag{52}
$$

ここで $w\mid j_0$ である。プライムを $w$ による微分として

$$
g_M=\gcd(G,R_b J_b),\qquad
 g_B=\gcd(R_b,R_b'G\delta I_b).\tag{53}
$$

$v$ の二つの符号にわたる積を見る。各右辺が非零であることは、対応する左辺の二因子がともに非零であることと同値である。

$$
\prod_{v^2=n/\delta}(\delta B)=w^2R_b,\qquad
 \prod_{v^2=n/\delta}(\delta L)=J_b/\delta .\tag{54}
$$

$B=0$ の側では一次への簡約により $j_1\delta L=I_b$ となる。これらの検査により、単純点の二群を重複なく扱える。

### 56個の単純点

各二次体上で $G$ は $\delta$ と互いに素な平方自由の三次式であり、$\deg R_b=6$ および $\gcd(R_b/g_B,g_B)=1$ が成り立つ。以下は boundary133.py の厳密計算による $u$ の一根当たりの数である。

$$
\begin{array}{c|cc|cc}
 \text{factor}&\deg g_M&\deg g_B&M=0&B=0\\\hline
 u^2-2u+2&1&2&4&4\\
 u^2-u-1&1&3&4&3\\
 u^2-u+1&0&0&6&6
\end{array}\tag{55}
$$

実際、$G$ の根で $g_M\ne0$ なら、$v$ の二つの符号についての積を考えることで、どちらの非零の $v$ でも $B L\ne0$ が分かる。$R_b$ の根で $g_B\ne0$ なら $v=-j_0/j_1$ が唯一の解で、$M L\ne0$ である。前者は $N$ で $v$ を局所的に消去して $G$ を用い、後者は $B$ の一次への簡約で $v$ を消去して $R_b$ を用いると、それぞれ単純なことが分かる。両群に重複はない。中央の行では $g_M=w-u$ であり、表から除いた $w=u=t$ のとき $v=-u$ も解となる。このとき $B=L=-4(u+1)\ne0$ なので、共役根ごとに一点を加える。以上で $k=1$ の点が $2(8+7+12+1)=56$ 個ある。

### 有理数上の別計算

式(49)による $u,t,v,w$ の有理数上の商代数を $\mathcal D$、その四式のヤコビ行列式を $J_b^*$ とする。quotient133.py は単項式基底と乗法行列を計算する。$LJ_b^*$ による乗法を $m$ として次を得た。

$$
\dim_{\mathbb Q}\mathcal D=70,\qquad \operatorname{rank}m=\operatorname{rank}m^2=56 .\tag{56}
$$

安定した像には両因子が単元である局所成分だけが残る。ヤコビ判定より各成分は単純である。これで代数閉包上の点数を再確認できる。

### 二次の寄与を持つ二点

$\xi^2-\xi-1=0$ の各根で

$$
(u,v,t,w,\alpha,\eta,z)=(\xi,\xi,\xi,\xi-2,-8\xi-4,14\xi+8,0).\tag{57}
$$

と置く。ここで $\mathcal F=\lambda=0$ である。上記の変数順で $(\mathcal F,\lambda)$ のヤコビ行列の左上六次小行列式と全行列式はそれぞれ

$$
-128\xi-96,\qquad -18432\xi-11264,\tag{58}
$$

であり、両方とも非零である。従って $z$ が局所変数となり、曲線上で $\lambda$ は単純零点を持つ。ここからさらに $2\cdot2=4$ の寄与を得る。

より具体的には、最初の六式から先頭の六変数を解く。この解に沿う $\lambda$ の微分係数は、六変数のヤコビ行列に関するシュール補元で与えられる。$z$ を局所変数として次を得る。

$$
z\lambda(z)=\frac{-18432\xi-11264}{-128\xi-96}z^2+O(z^3).\tag{59}
$$

この二点は $\lambda=0$ であり、前の56点には含まれない。$z\ne0$ なら二つの補助変数を単元係数で消去でき、他の式の変換も可逆であるため、六式を用いた持ち上げは局所重複度を保つ。

零付近の寄与は $56\cdot1+2\cdot2=60$ である。境界を解の位置の特定に用い、摂動したトーラス内で重複度を数える。

### 鏡映によるもう一方の境界

$(u,v,t,w,z)\mapsto(v,u,w,t,1/z)$ により、摂動前の五式は次に移る。

$$
-K'/z,\quad h'/z^2,\quad H'/z,\quad -T'/z,\quad
 (-P'+K'\Delta+d_0H')/z^2 .\tag{60}
$$

第二式に $z^2$ を掛けると、摂動項は $\varepsilon(z^2+u^2t^2)$ に移る。$\varepsilon$ の係数はすべての境界点で引き続き単元である。従って同じ摂動系で $z=\infty$ の近くにさらに 60 の寄与がある。各座標系では補助変数を含めた空間で互いに交わらない小近傍を取る。$z\ne0$ で $\alpha,\eta$ が一意なので、異なる近傍の解を消去後に重複して数えることはない。すでに $\Delta\ne0$ で数えた他の点はすべてある環状領域 $0<c\le \lvert z\rvert\le C_0$ に留まる。$\varepsilon$ を十分小さくすれば、二つの境界からの寄与はこの環状領域を避け、互いにも分離する。

特に四次式に伴って動く四点でも $p(1)\ne0$ なので $z$ の極限は有限で非零である。元の閉球も同じ環状領域に収められる。境界に近づく解が境界に達するのは極限においてである。非零の摂動を固定すればトーラス内の孤立解であり $\Delta=0$ を避ける。

$$
\begin{array}{l|r}
 \text{source off }\Delta=0\text{ outside the original balls}&\text{multiplicity}\\\hline
 \text{two curves and four lines of [5]}&28\\
 \text{moving quartic}&8\\
 z\to 0&60\\
 z\to\infty&60\\\hline
 \text{total}&156
 \end{array}\tag{61}
$$

### すべての寄与の同時保存

第一摂動をここで固定する。追加した孤立零点の周りで $\Delta=0$ と元の閉球を避け、互いにも交わらない小閉球を取る。次に式(40)の係数族内で十分小さい第二摂動を行う。

[3, 式(59)〜(61)] と [5, 第5節] により $\Delta=0$ 上に重複度込みで98のトーラス孤立零点を確保できる。$z=u^2/v^2$ における $K',h',X,Y$ の係数への射影は全射であり、一般の解数は98である。[3, 式(61)] の変更はこの射影を保ち、その各解で $AB\ne0$ とできる。さらに $d_0$ の定数項を変えて次を満たす。

$$
a_0(A+B)+d_0AB\ne0 .\tag{62}
$$

これは [3, 式(60)] で局所イデアルを一致させる行列式である。$h'$ の係数は独立に動かせるため、第一摂動にいくらでも近いところでこの選択ができる。

各摂動に対し、対象の各球面で正規化した写像はホモトピーでつながる。写像度は局所複素重複度の和である。$\mathbb C^5$ の開集合内のコンパクト解析的部分集合は有限なので、球内の正次元成分は境界に達する必要がある。よって元の球は方向ごとに少なくとも1を保ち、新たな球は同一の系で156を保つ。

$$
\#\{\text{required directions}\}\le 860-98-28-8-60-60=606 .\tag{63}
$$

[3, 第6節] によりこの分岐には鏡映固定方向がない。各軌道は二元、各ファイバーの長さは3であり、$606/2=303$ と $3\cdot606=1818$ を得る。以上で定理3を示した。

### 結論の範囲

52語は必要条件を通過した候補である。異なる実現が同じ語を与える可能性もある。最後の二重根の排除は未解決である。実配置の存在も定数分岐での長さ3のファイバーの存在も、これらの上界からは従わない。

$$
\begin{array}{l|rr}
  &\text{v3.132}&\text{v3.133}\\\hline
  \text{orders with one double}&73&52\\
  \text{reflection class bound}&60&46\\
  \text{directions at fixed }t,w&\le4&\le2\\
  \text{directions without fixed ratios}&\le734&\le606
 \end{array}\tag{64}
$$

### 参考文献

1. Okino, K. (2026). Generative Structural Theory v3.119 — Five Coordinates and Residual Surfaces for Five Binary Forms of Degree Nine. SD Lab LLC. DOI 10.5281/zenodo.25507250
2. Okino, K. (2026). Generative Structural Theory v3.123 — Seventeen Distinct Split Roots for Five Binary Forms of Degree Nine. SD Lab LLC. DOI 10.5281/zenodo.25530280
3. Okino, K. (2026). Generative Structural Theory v3.130 — Endpoint Directions and Real Root Spacing for Five Binary Forms of Degree Nine. SD Lab LLC. DOI 10.5281/zenodo.25560087
4. Okino, K. (2026). Generative Structural Theory v3.131 — Eighteen Distinct Split Roots for Five Binary Forms of Degree Nine. SD Lab LLC. DOI 10.5281/zenodo.25560112
5. Okino, K. (2026). Generative Structural Theory v3.132 — Signed Orders and Endpoint Directions for Five Binary Forms of Degree Nine. SD Lab LLC. DOI 10.5281/zenodo.25560129
6. Bernshtein, D. N. (1975). The number of roots of a system of equations. Functional Analysis and Its Applications, 9(3), 183–185. [https://doi.org/10.1007/BF01075595](https://doi.org/10.1007/BF01075595)
