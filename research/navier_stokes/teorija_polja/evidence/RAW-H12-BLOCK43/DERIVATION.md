# H12 · Od pune jednadžbe do provjere predznaka

## 1. Referenca, puni rezidual i pogreška

Za glatko solenoidalno polje nulte sredine na normiranom torusu $[0,2\pi]^3$ bez vanjske sile koristimo

$$
u_t+(u\cdot\nabla)u+\nabla p=\nu\Delta u,\qquad
\nabla\cdot u=0,\qquad -\Delta p=\partial_i u_j\,\partial_j u_i .
$$

Lerayeva projekcija $\mathbb P$ uključuje djelovanje tlaka. Stavimo $A=-\Delta$, $N(w)=-\mathbb P((w\cdot\nabla)w)$, $\omega=\nabla\times u$ i $S_w=\operatorname{sym}\nabla w$. Iz periodičnosti i nestlačivosti slijedi

$$
E=\tfrac12\|u\|_2^2,\quad Z=\tfrac12\|\omega\|_2^2,\quad
J=\|Au\|_2^2,\quad P=\int\omega^\top S_u\omega,\quad
E'=-2\nu Z,\qquad Z'=P-\nu J .
$$

U ovom zapisu integral koristi normiranu mjeru. Na svakoj ćeliji kontinuirana referenca $v$ je kubik u lokalnom vremenu $s\in[0,1]$. Za $e=u-v$ vrijedi

$$
f=v_t+\nu Av-N(v),\qquad
e_t+\nu Ae=DN(v)[e]+N(e)-f .
$$

Na prijelazu u 21. ćeliju zadržavamo cijeli dotadašnji izlaz i nove koeficijente postavljamo na nulu. Derivacije reference mogu imati skok. Kontinuitet reference dopušta prijenos obiju ograda bez dodatnog skoka pogreške.

Za svaki izlaz konvolucije računamo $F_{k,j}\ge\sup_{s\in[0,1]}|\widehat f_k(s)|$ Bernsteinovim ogradama do stupnja šest. Definiramo

$$
r_{0,j}^2=\sum_k F_{k,j}^2,\qquad r_{1,j}^2=\sum_k |k|^2 F_{k,j}^2.
$$

Kod zaokružuje korijene prema gore. Broj aktivnih modova ograničava samo $v$. Primjerice, 3 200 modova u 21. ćeliji daje 83 828 izlaznih indeksa za rezidual. Nepoznata pogreška može imati beskonačan spektar.

## 2. Odabir modova u BLOCK43

Početni nosač je r24 iz [TRANSFER41](../RAW-H12-TRANSFER41/README.md). Za predstavnika $k>-k$ izvan tog nosača [izbor](select43.py) koristi silazni poredak

$$
W_k=\sum_{j=21}^{24}|k|^2(Q F_{k,j})^2,
$$

gdje je $Q$ cjelobrojno mjerilo koeficijenata. U računu sa zamjenom izbacuju se samo parovi izvan početnog podatka. Njih rangiramo uzlazno prema

$$
V_k=\sum_{j=21}^{24}|k|^2
  \left|41472\,c_{1,k,j}+9|k|^2c_{0,k,j}\right|^2,
\quad
\widehat v_{k,j}(s)=Q^{-1}\sum_{\ell=0}^3 c_{\ell,k,j}s^\ell.
$$

Izraz u normi je $1800Q(\partial_t+\nu A)\widehat v_{k,j}(0)$ jer $h=25/576$ i $\nu=1/200$. Ovo je heuristika za odabir. Vrednovanje koristi novi proračun kubika i svih reziduala od početnog polja. Postotak smanjenja za četiri ćelije koristi omjer zbrojeva gornjih ograda $r_1$. On se razlikuje od postotka smanjenja prenesene ograde $b$.

## 3. LAP44 · Procjena deformacije polja Av

Pišemo $a=\|e\|_2$, $b=\|\nabla e\|_2$, $D=\|Ae\|_2$. Iz $P(w)=-\frac43\int\operatorname{tr}(S_w^3)$ koeficijent uz $x^2$ u $P(v+xe)=\langle N(v+xe),A(v+xe)\rangle$ daje

$$
\langle DN(v)[e],Ae\rangle
=-4\int\operatorname{tr}(S_vS_e^2)-\langle N(e),Av\rangle .
$$

Integracijom po dijelovima $\langle N(e),Av\rangle=\int e^\top S_{Av}e$. Uz ogradu $\ell$ iz [TRANSFER41](../RAW-H12-TRANSFER41/DERIVATION.md) zato vrijedi

$$
\tfrac12(b^2)' \le \ell b^2 +m a^2+r_1 b+P(e)-\nu D^2,\qquad
m\ge \|S_{Av}\|_{\infty,op}.
$$

Polje $Av$ ostaje solenoidalno, nulte sredine, s istim Fourierovim nosačem i istim stupnjem kubika. Za svaki koeficijent množimo s $|k|^2$ prije [procjene](lap44.py). Na tom polju primjenjujemo istu prostornu interpolaciju, Bernsteinovu ogradu vremenske promjene i kontrolu zaokruživanja kao za $S_v$. Ako je $F_{Av}$ dobivena gornja ograda Frobeniusove norme, simetričnost i nulti trag daju

$$
\boxed{m_{\mathrm{novi}}=\min(m_{\mathrm{stari}},\sqrt{2/3}\,F_{Av}) .}
$$

Za $Av$ se koristi mjerilo $U=2^{26}$ u oba smjera cjelobrojne transformacije, uz nepromijenjene kontrole iz [cube.cpp](../RAW-H12-TRANSFER41/cube.cpp) i dodatak $3\delta/U$ iz prethodnog izvoda. Prelazak na manje mjerilo povećava uračunatu pogrešku zaokruživanja. Kod za $v$ zadržava $2^{36}$. Dvije transformacije izvode se slijedno.

Za samointerakciju koristimo [SELF42](../RAW-H12-TRANSFER41/DERIVATION.md). U svakom podkoraku primjenjuje se [usporedba za brzinu i gradijent](../RAW-H12-TRANSFER41/self42.py) sa strogo provjerenim radijusom $B_i<R_i$. Oznake $A_i,B_i$ znače gornje ograde za $a,b$ na cijelom podkoraku. Kod bira manju valjanu izlaznu ogradu i prenosi je bez ponovnog postavljanja na nulu. U [integralnoj bilanci](balance44.py) zadržane su stare, šire geometrijske ograde uz nove $A_i,B_i$.

## 4. Lokalni predznak i profinjenje

Neka su $M_p$ ograde za $\|A^{p/2}v\|_2^2$, $U_i$ gornja ograda polinoma $Z_v'$ i $d_f$ ograda za $|\langle f,Av\rangle|$. Razvoj $P(v+e)$, viskoznog kvadrata i $Z_v'$ uz [LOCAL38](../RAW-LOCAL38/DERIVATION.md) i [oštriji linearni član](../RAW-H12-TRANSFER41/DERIVATION.md) daje

$$
\begin{aligned}
 Z' \le{}& U_i+d_f
 +\ell\min(\sqrt{M_1}B_i,2\sqrt{M_2}A_i)
 +\ell B_i^2\\
 &+2\nu\min(\sqrt{M_3}B_i,\sqrt{M_4}A_i)
 +\max(0,k(B_i))B_i^2 .
\end{aligned}
$$

Funkcija $k$ omeđuje preostalu samointerakciju s disipacijom prema SELF42. Negativna desna strana kontrolira svaki trenutak u podkoraku. Pozitivna desna strana ne određuje predznak.

[Profinjenje](refine44.py) počinje na izlazu 40. ćelije iste putanje LAP44. Za $n$ djeljiv sa 16, svaki korak duljine $h/n$ pripada jednom od prethodnih šesnaest dijelova. Zadržava se njegova ograda $U_i$ i sve ograde reference i reziduala. U obje funkcije prijenosa mijenja se samo skalarno trajanje koraka. Za $n=16$ svaka se vrijednost uspoređuje s prijašnjim zapisom. U gušćim podjelama ponovno se računa puni slijed usporedbi s prenošenjem obiju ograda.

Predznak je provjeren od vremena nula do kraja 43. ćelije najboljim lokalnim računom. Zasebna kontrola pogreške pri 16 dijelova prelazi taj kraj. Profinjenje se ovdje zaustavlja na zadnjoj dostupnoj ćeliji arhive BLOCK43. To ostavlja otvoren nastavak. Sve tvrdnje o kontinuiranom rješenju uvjetovane su ispravnošću izvoda i računalnih ograda za periodički problem.
