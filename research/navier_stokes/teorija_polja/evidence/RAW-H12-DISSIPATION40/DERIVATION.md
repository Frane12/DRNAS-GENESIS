# H12 · Dvije procjene koje zadržavaju viskoznost

Koristimo normirani torus, nultu sredinu, nestlačivo polje bez vanjske sile i oznake iz [POWER35](../RAW-STRAIN-POWER35/DERIVATION.md) i [ADAPT36](../RAW-STRAIN-ADAPT36/DERIVATION.md). Sve tvrdnje o kontinuiranom rješenju podrazumijevaju ispravnost tih izvoda i računalnih ograda.

Neka je $A=-\Delta$, $N(u)=-\mathbb P(u\cdot\nabla u)$, $v$ kontinuirana kubična referenca, $e=u-v$ i $f=v_t+\nu Av-N(v)$. Točna jednadžba pogreške glasi

$$
e_t+\nu Ae=DN(v)[e]+N(e)-f.
$$

Pišemo $a=\|e\|_2$, $b=\|\nabla e\|_2$, $D=\|Ae\|_2$. U svakoj ćeliji $g$ omeđuje operatorsku normu deformacije i $\sqrt2g$ njezinu Frobeniusovu normu, $m$ omeđuje operatorsku normu deformacije $Av$, a $F_k$ je gornja ograda za $|\widehat f_k|$. Uključeni su svi izlazi konvolucije. Fourierov nosač ograničava samo referencu.

## 1. Rezidual u jednadžbi brzine

Za svaki $\lambda\ge0$ i $s=|k|^2>0$ dovršavanje kvadrata daje

$$
F_k |\widehat e_k|\le \nu(s+\lambda)|\widehat e_k|^2+
\frac{F_k^2}{4\nu(s+\lambda)}.
$$

Nakon zbrajanja prva komponenta poništava $-\nu b^2$ i ostavlja $\nu\lambda a^2$. Transport pogreške i njezina samointerakcija ne mijenjaju njezinu ukupnu energiju. Odatle

$$
\boxed{\tfrac12(a^2)'\le(g+\nu\lambda)a^2+
\frac1{4\nu}\sum_{k\ne0}\frac{F_k^2}{|k|^2+\lambda}.}
$$

To preciznije razlikuje rezidual na visokim i niskim frekvencijama. Ispitujemo nulu i potencije dvojke od 32 do 8192. Svaka usporedba zasebno vrijedi za istu ulaznu ogradu. Na kraju koraka biramo najmanju od tih ograda i prethodne ograde za $a$. Za cijeli korak uzimamo maksimum ulaza i tako odabranog izlaza, označen s $A_i$. To slijedi iz monotonosti rješenja svake skalarne usporedbe s konstantnim koeficijentima.

## 2. Tangenta za disipaciju gradijenta

Na dijelu koraka gdje je $b<R$, uz $C_s=6/7$ i $x=D/b$, iz prethodnog kubičnog identiteta imamo

$$
|P(e)|\le C_s(bD)^{3/2}\le C_s R b^2 x^{3/2}.
$$

Za $y>0$ konkavnost potencije $3/4$ u varijabli $x^2$ daje $x^{3/2}\le 3x^2/(4y)+y^3/4$. Izaberimo $y\ge 3C_sR/(4\nu)$ i stavimo $\eta=\nu-3C_sR/(4y)\ge0$. Slijedi

$$
|P(e)|-\nu D^2\le C_s R y^3 b^2/4-\eta D^2.
$$

Za bilo koji $L\ge0$ iz $\|(A-L)e\|_2^2\ge0$ izlazi $D^2\ge 2L b^2-L^2a^2$. Kombiniranje daje

$$
\boxed{\tfrac12(b^2)'\le
(\gamma g+C_sRy^3/4-2\eta L)b^2+
(m+\eta L^2)A_i^2+r_1 R,\qquad \gamma\ge2/\sqrt3.}
$$

Za $b=0$ desna strana ostaje nenegativna. U procjeni gradijenta raspoloživa viskoznost raspodijeljena je jednom. Jednadžba brzine služi kao zasebna usporedba za $A_i$.

[Implementacija](dissipate.py) prvo nalazi valjan radijus $R$ metodom ADAPT36, uz ažurirani $A_i$. Za dodatnu procjenu uzima dva cjelobrojna prijedloga za $L$ iz omjera ograde gradijenta i $A_i$. Vrijednost $y$ biramo blizu $L^{1/4}$ uz navedeni donji prag. Prijedlog se prihvaća samo ako smanji izlaz. Ista se stroga nejednakost $\max(b_{\rm ulaz},b_{\rm izlaz})<R$ provjerava nakon izbora. Ako početni traženi radijus izostane, algoritam staje. To ostavlja mogućnost da bi izravno traženje radijusa unutar nove nejednakosti prošlo dalje.

## 3. Kako se provjerava predznak

Za $Z=\|\nabla u\|_2^2/2$ koristimo [gornju ogradu LOCAL38](../RAW-LOCAL38/DERIVATION.md). Kod 16 dijelova ponovno se ograniči polinom $Z_v'$ na svaki dio. Ostale ograde reference i reziduala ostaju one cijele izvorne ćelije. Prenose se oba izlaza pogreške. Brojimo uzastopne dijelove od početka s gornjom ogradom $Z'<0$. Prvi neodlučeni predznak ne zaustavlja prijenos pogreške ako njegova usporedba prolazi.

Za pune ćelije koristimo [RELATIONS37](../RAW-RELATIONS37/BOUNDS.md) uz maksimum svih unutarnjih ograda i izlaz zadnjeg dijela. Na tim se krajevima odvojeno ispituju energija, enstrofija, omjer $Z/E$ i integral proizvodnje $\int_0^t P$. Pozitivan integral sam za sebe ne daje predznak u svakom trenutku.

## 4. Zašto podjela preostalog dijela 29. ćelije ima granicu

Sljedeći zaključak vrijedi samo za nastavak iz zatečenih gornjih ograda i uz postojeće skalarne usporedbe. Rezultat se odnosi na dostatni test. On ne ograničava životni vijek fluida.

Nakon 28,5 ćelija dobivamo $a_0\approx0{,}001651962$ i $B_0\approx0{,}094705123$ kao **ulazne ograde**. Stavimo

$$
c=(3C_s/(4\nu))^2,\qquad \kappa=27C_s^4/(256\nu^3).
$$

Vrijedi $c a_0 B_0>2{,}586$ i $3C_sB_0\ge4\nu$. U ovoj ćeliji $g>\nu$. Obje skalarne usporedbe brzine stoga prenose vrijednosti najmanje $a_0$. Za svaku novu probu $R>B\ge B_0$ prevladavajući argument maksimuma u staroj usporedbi je $x_*=cR^2$ i $k_\nu(R)=\kappa R^4$.

**Zašto tangenta ovdje ne može ukloniti tu prepreku.** Uvrštavanje $x_*$ u nejednakost iz drugog odjeljka daje $C_sRy^3/4\ge\kappa R^4+\eta x_*^2$. Neka je $Y$ varijabla skalarne usporedbe za kvadrat norme gradijenta. Dok je $0\le Y\le R^2$ vrijedi $\sqrt{Y}/A_i\le R/a_0\le x_*$. Zato je razlika između desne strane tangentne usporedbe i homogenog izraza $(\gamma g+\kappa R^4)Y$ najmanje

$$
\eta\big[(x_*^2-2L)Y+L^2A_i^2\big]
\ \ge\ \eta Y(x_*^2-Y/A_i^2)\ \ge\ 0.
$$

To vrijedi za svaki dopušteni $L,y$. Za konstantni izvor i koeficijent usporedna putanja je monotona. Pri prihvaćenom koraku zato cijela leži ispod radijusa. Za stari normni i kvadratni oblik donja granica istog homogenog izraza slijedi izravno iz nenegativnih izvora.

**Jedan korak.** Za trajanje $s=25/(576\cdot16)$ nužno je $4s\kappa B_0^4\exp(1+4s\gamma g)<1$, po [maksimizaciji iz ADAPT36](../RAW-STRAIN-ADAPT36/DERIVATION.md). [Izračun](limit40.py) daje donju ogradu 1,1192128439. Dakle nijedan stalni radijus ne može proći upravo taj korak uz prenesene ograde.

**Proizvoljno sitna podjela od te točke.** Za korijen usporedne putanje $q=\sqrt Y$ dobivamo $q'\ge\kappa R^4q\ge\kappa q^5$ do kraja svakog prihvaćenog dijela. Isto vrijedi za normnu usporedbu. Zaokruživanje izlaza ide prema gore pa slijedi

$$
B_{i+1}^{-4}\le B_i^{-4}-4\kappa\Delta t_i,\qquad
\sum_i\Delta t_i < \frac{1}{4\kappa B_0^4}<0{,}006824.
$$

Zbroj se teleskopski skraćuje. Ova granica leži unutar iste 29. ćelije, čime su opravdane pretpostavke o njezinim koeficijentima. Preostala polovica ćelije traje $25/1152\approx0{,}0217014$. Nijedna daljnja podjela s ovim ulazom i ovim pravilima ne doseže njezin kraj.

U [dodatnom lokalnom pokusu](limit.json) od zamrznute točke, pri duljini koraka $h/1024$ prolazi još 149 dijelova. Time se kontrola pogreške produljuje do $733325/589824\approx1{,}243295$, a gornji vremenski prag metode pri istom nastavku ostaje ispod 1,243803. Dodatni pokus nije ponavljao ogradu predznaka. Ponovna procjena **prije** polovice 29. ćelije može dati drukčiji ulaz. Ovaj argument tada treba izračunati iznova.
