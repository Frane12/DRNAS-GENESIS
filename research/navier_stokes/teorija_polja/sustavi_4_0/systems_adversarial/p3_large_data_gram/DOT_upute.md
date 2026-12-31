# Upute za DOT

## Od sporih 3D profila do zajedničke ograde

**Zadatak.** Za proizvoljno zadano početno polje izgradi put od već dokazane klase do tog polja. Na putu pronađi procjenu koja ostaje ograničena pri približavanju prvom kritičnom parametru. Ta je procjena glavni otvoreni korak. Opća regularnost 3DNS ostaje otvorena.

## 1. Odredi što mora biti uniformno

Radi s neforsiranim Navier–Stokesovim jednadžbama na $\mathbb R^3$, uz $\nu>0$. Neka je $U_0=(U_h,U_3)$ proizvoljno glatko solenoidalno polje kompaktne potpore. Odaberi glatko horizontalno polje $h(y,z)$ kompaktne potpore s $\operatorname{div}_y h=0$. Dopušteno je $h=0$.

Traži konstantu koja smije ovisiti o $U_0,h,\nu$ i fiksnom $\varepsilon_0>0$. Mora vrijediti za sve članove promatrane obitelji i sve njihove regularne vremenske intervale do zajedničkog roka sa str. 2. Zabilježi svaku ovisnost o parametru ili budućoj normi rješenja.

## 2. Izgradi put do ciljnog polja

Neka je $\Pi$ Lerayeva projekcija, $y=x_h$ i $z=\varepsilon x_3$. Za $0<\varepsilon\le1$ postavi

$$
u_0^{(\varepsilon)}
=\Pi\!\left[\big((1-\varepsilon)h+\varepsilon U_h,\ U_3\big)
(x_h,\varepsilon x_3)\right].
$$

Pri $\varepsilon=1$ vrijedi $u_0^{(1)}=U_0$. Na drugom kraju usporedi s referencom $V_0^\varepsilon=\Pi[(h,U_3)(x_h,\varepsilon x_3)]$. Omeđenost projekcije na $L^3$ i promjena varijable daju

$$
\|u_0^{(\varepsilon)}-V_0^\varepsilon\|_3
\le \|\Pi\|_{3\to3}\,\varepsilon^{2/3}\|U_h-h\|_3 .
$$

Primijeni [CORE-RETURN-FLUX-v1](https://github.com/Frane12/DRNAS-GENESIS/blob/8b1a286249de852aae79406a5fb4dff24c893b8c/research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/MIDDLE_CORE_ARBITRARY_VERTICAL_CORE_FLUX_LERAY_RETURN.md) s fiksnim profilima. Izaberi $\varepsilon_0$ dovoljno malen da razlika uđe u dopuštenu kuglu poremećaja. Zatim fiksiraj $\varepsilon_0$ za ostatak dokaza.

## 3. Razdvoji tri dijela dokaza

Neka je $\mathcal R$ skup parametara iz $[\varepsilon_0,1]$ za koje je rješenje globalno regularno.

- **Nepraznost.** Zapiši prag iz prethodnog koraka i provjeri da $\varepsilon_0\in\mathcal R$.
- **Otvorenost.** Dokaži neprekidnost puta u $H^s$, $s>5/2$. Za globalni član odaberi vrijeme strogog ulaska u područje male enstrofije. Primijeni stabilnost do tog vremena.
- **Zatvorenost.** Za niz iz komponente koja sadrži $\varepsilon_0$ dokaži da je i njezin desni rub regularan. Sama konvergencija početnih polja to ne jamči.

<!-- page -->

# Procjena koja bi zatvorila prijelaz

## 4. Najprije fiksiraj zajednički rok

Za rješenje s parametrom $\varepsilon$ piši $X=\|\nabla u\|_2^2$, $Y=\|\Delta u\|_2^2$. Na kompaktnom parametarskom intervalu postavi

$$
E_{\max}=\tfrac12\sup_{\varepsilon_0\le\varepsilon\le1}
\|u_0^{(\varepsilon)}\|_2^2<\infty .
$$

Za svaki regularni interval $[0,T]$ kinetička energija daje $\int_0^T X\,dt\le E_{\max}/\nu$. Odaberi $X_{\rm safe}>0$ tako da $C(2E_{\max})^{1/4}X_{\rm safe}^{1/4}\le\nu/2$. Ovdje $C$ uključuje konstante iz interpolacije i enstrofijske procjene

$$
\tfrac12 X'+\nu Y\le C(2E_{\max})^{1/4}X^{1/4}Y .
$$

Ispod praga enstrofija više ne raste i vrijedi standardni jaki nastavak. Zato odaberi

$$
T_{\rm safe}>\frac{E_{\max}}{\nu X_{\rm safe}} .
$$

Svaki član koji regularno dosegne taj rok morao je ranije pasti strogo ispod praga. Dovoljno je kontrolirati preživljavanje obitelji do tog jednog konačnog vremena.

## 5. Primarni cilj je potpisani tlačni rad

Neka je $Q=I-\Pi$, $b=\nabla p=-Q((u\cdot\nabla)u)$, $D=Q(|u|^2u)$ i $J_4=-\langle b,D\rangle$. Razlikuj sondu $D$ od viskozne disipacije $D_4$. Za $N=\|u\|_4^4$ vrijedi

$$
\tfrac14 N'+\nu D_4=J_4,\qquad
D_4=\int |u|^2\big(|\nabla u|^2+2|\nabla |u||^2\big)\,dx .
$$

**Otvoreni zadatak.** Dokaži za sve regularne prefikse do $T_{\rm safe}$, s istim $0\le\theta<1$ i konačnim nenegativnim konstantama $C_1,C_2$,

$$
\int_0^T J_4\,dt\le
\theta\nu\int_0^T D_4\,dt+C_1+C_2\int_0^T XN\,dt .
$$

Prvo pokušaj s $C_2=0$. Općenitiji oblik dovoljan je jer Grönwall i energija daju

$$
N(T)\le\big(\sup_\varepsilon N(0)+4C_1\big)
\exp(4C_2 E_{\max}/\nu).
$$

**Kako prenijeti ogradu na rub.** Na svakom kraćem regularnom intervalu graničnog rješenja primijeni kontinuiranu ovisnost o početnom polju. Ista ograda prelazi na granicu. Na konačnom vremenu ograničen $L^\infty_tL^4_x$ omogućuje nastavak po Serrinu. Tako bi se dosegnuo zajednički rok, a zatim i globalnost.

<!-- page -->

# Izravni Gram i provjera rezultata

## 6. Provjeri pojačanje kriterija U2

Polazi od [CORE-UNIFORM-DIRECT-v1](https://github.com/Frane12/DRNAS-GENESIS/blob/8b1a286249de852aae79406a5fb4dff24c893b8c/research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/MIDDLE_CORE_TERMINAL_UNIFORMITY_PDF_AND_DIRECT_GRAM_RATE.md). U oznakama tog izvoda definiraj

$$
c_0=1519\nu^2/150,\qquad G_d(t)=\frac{c_0 X(t)}{\nu}\|D(t)\|_2^2,
\qquad L_d(T)=\sup_{0\le t\le T}G_d(t).
$$

**Izvod za neovisnu provjeru.** Pretpostavi konačno maksimalno vrijeme $T_*$. Za svaki fiksni $s<T<T_*$ integriraj bilancu četvrtog momenta počevši od $s$,

$$
N(T)\le N(s)+4\sqrt{\nu/c_0}\sqrt{L_d(T)}
\int_s^{T_*}\|u(t)\|_\infty\,dt .
$$

Upotrijebi donju ogradu $N(T)\ge c_\nu(T_*-T)^{-1/2}$ i konačnost $\int_0^{T_*}\|u\|_\infty\,dt$ iz U2. Pomnoži sa $\sqrt{T_*-T}$, prvo uzmi donji limes za $T\uparrow T_*$ i tek tada pusti $s\uparrow T_*$. Time se dobiva nužan rast

$$
(T_*-T)L_d(T)\longrightarrow+\infty .
$$

Dakle, za nastavak kroz kandidat $T_0<\infty$ dovoljno je dokazati $\liminf_{T\uparrow T_0}(T_0-T)L_d(T)<\infty$. Ostaje dokazati takvu kontrolu na graničnoj putanji. Za prijenos s obitelji koristi zajedničke procjene na istim vremenima.

## 7. Ako procjena zakaže, lociraj prvi gubitak kontrole

Prati niz $\varepsilon_n\uparrow\varepsilon_c$ i prva vremena na kojima procjena prelazi rastuće razine. Usporedi koncentraciju brzine i enstrofije, $G_d$, poravnanje tlaka sa sondom, pozitivne i negativne povratke rada, materijalni trzaj, brze vertikalne modove i utjecaj okolnih zona. Zadrži puni kanonski tlak i rezervu $\tfrac34D_3$.

Razdvoji stvarni rad, pogrešku potpisanog rada i gubitak kvadratne akcije prema [analizi rastućih terminala](https://github.com/Frane12/DRNAS-GENESIS/blob/8b1a286249de852aae79406a5fb4dff24c893b8c/research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/MIDDLE_CORE_GRAM_GROWING_TERMINALS.md). Za svaku procjenu reci što ona ograničava i gdje se ta veličina pojavljuje u bilanci sa str. 2.

## 8. Što predati u registar

| Oznaka | Potreban rezultat |
|:---|:---|
| CLASS | Nova globalna klasa s izričitim pretpostavkama. |
| UNIFORM | Zajednička ograda i popis svih ovisnosti konstante. |
| REMOVAL | Točno naveden uvjet koji je uklonjen. |
| BRIDGE | Dokazan prijelaz između klasa ili do graničnog parametra. |
| OBSTRUCTION | Dokazana prepreka određenoj strategiji. |
| UNIVERSAL | Zatvoren put za svaki ciljni podatak u deklariranom prostoru. |

Za širi prostor podataka posebno opravdaj prijelaz iz kompaktno podržanih polja. Gustoća sama ne prenosi globalne ograde.
