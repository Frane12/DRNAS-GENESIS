# DRNAS 4.0.1 — neovisni MIX audit: egzaktna zakrivljenost, realna povratna dinamika, visoke kontrole

Izvor: [integracija 4.0.1, 810ae72](https://github.com/Frane12/DRNAS-GENESIS/commit/810ae72a41052623f23515a40cc5e4f1e4189066), objavljeni mix.py i results/mix_remainder.json. Ovaj audit koristi istu početnu konfiguraciju i originalnu zaključanu linearnu prognozu, bez prepravljanja. Puna periodička neforsirana 3D Fourier-Galerkinova evolucija, ν=.02, prostorne sredine, cutoff |k_i|<n/3, RK4. Nije R³ niti formalni intervalski certifikat; ¾D3 netaknuto.

## Egzaktan prvi nedostajući derivacijski član

Za cikličke i,j,k, u_i=(sin x_k+cos x_j+.8 sin(3x_j)cos(2x_k))/sqrt(3.48). Polje je solenoidalno. Y=Z'. Egzaktni Fourierov račun u Q(A,i), A²=25/87, A>0, bez rezanja modova, daje U=1, Z=77/29,

Y(0)=-701/725,
Y'(0)=627960223/209724375,
Y''(0)=-50259611599/5243109375<0.

Od Y''(0), dio 2P''=-40283296/8388975, dio -2νA2''=-1194407219/249671875, zbroj egzaktno Y''. Oba negativna. Kod exact_initial.py daje nula za koeficijente iracionalnog A-dijela.

Linearni lock: Ylin(t)=−.966896551724+2.99421668559t, predviđeni nulti prelazak .32292136918. Prva neobuhvaćena derivacija u Y je Y'' (treći od Z), odnosno koeficijent −4.7929203841 uz t². Naknadni kvadratni polinom nema realnu nulu (diskriminanta −9.571699208), ali **nije nova slijepa prognoza** i nema dokazani ostatak.

Uz L=−Δ, N=B(u,u)=−P[(u·∇)u], v=u_t, J=u_tt, K=u_ttt, vrijedi
v=N−νLu; J=B(v,u)+B(u,v)−νLv; K=B(J,u)+2B(v,v)+B(u,J)−νLJ,
Y''=2(3<Lv,J>+<Lu,K>).
Egzaktna evolucija same zakrivljenosti: H=u^(4)=B(K,u)+3B(J,v)+3B(v,J)+B(u,K)−νLK, Y'''=2(3<LJ,J>+4<Lv,K>+<Lu,H>). Nije konačna zatvorena skalarna dinamika. Zadržava cijeli tlak kroz Lerayeva projektora, faze i interakcije.

## Stvarni potpisani ostatak

Y(T)−Ylin(T)=∫₀ᵀ(T−s)Y''(s)ds. Kod neovisno integrira sam Y'' i oba dijela 2P'',−2νA2'', a ne samo oduzima predikciju od kraja. T=.4, Ylin=.230790122512.

| lane | Y(T) | integral ostatka | aps. defekt |
|---|---:|---:|---:|
| N24 .005 | -.358533076685 | -.589323201122 | 1.9243e-9 |
| N32 .005 | -.356659484764 | -.587449609667 | 2.3903e-9 |
| N48 .005 | -.356637494540 | -.587427619447 | 2.3946e-9 |
| N48 .0025 | -.356637494685 | -.587427617347 | 1.5016e-10 |
| N64 .005 | -.356637479261 | -.587427604168 | 2.3946e-9 |
| N80 .005 | -.356637479258 | not integrated | — |
| N80 .0025 | -.356637479403 | not integrated | — |
| N96 .005 | -.356637479258 | not integrated | — |

N48: integral 2P'' = −.325355838753, viskozni −.262071780694, isti zbroj kao originalni 4.0.1. Na svim pet visokim uzorcima Y<0, ni na gustim niskim N24/32/48/64 zapisima nema nule. Nema intervalskog dokaza između svih vremenskih uzoraka. U višim kontrolama pohranjeni su jets na t=0,.1,.2,.3,.4 radi H² kontrole, nisu izmišljeni gusti integrali.

## Tlak, deformacija, faze i memorija

Točno P'=∫ω·S²ω−ω·Hess(p)ω+ν ω·ΔS ω+2ν ω·S Δω. Za bandlimited polje izravna puna PDE tangenta računa se na 2n mreži, dok numerička trajektorija koristi Galerkinov rez. Na N48, t=0: P'=1.2539911014, conv/deformacija 1.2542608006, tlak −.0002696992, ν dio 0. Na t=.4: P'=.4944132353, deformacija .9735133654, tlak −.0796253859, ν −.3994739204. Defekt punog PDE rastava prema Galerkinu 8.24e-7, relativno curenje tangente izvan reza 1.55e-4. Na N64 isti t: P'=.4944137642, doprinosi .9735134095,−.0796253823,−.3994742626, defekt 4.34e-10 i leakage 2.86e-6. Neovisna Poisson/Leray kontrola gradijenta tlaka ~5.8e-16. Tlak rms pada .26426→.25557. To nije univerzalna kočnica, nego konkretan potpisani P' odgovor.

Modalni enstrofijski prijenos na rho²=13: −2.28849 na .4; novi modovi +2.96900, njihova stopa prijenosa T' ponderirana rho² mijenja se od +15.93658 na početku do −1.56527 na kraju. Pri .4 dominantni primatelj k=(1,-3,-2), najjači donor par (1,0,0)+(0,-3,-2) daje +.04827, faza 1.57240 rad; sljedeći −.00596 faza −1.23581. Zbroj potpisanih trijada izračunan na istom polju. Svi podaci za odabrane presjeke u arhivi. Novi modovi nisu slobodan novi izvor.

Toplinska memorija na N48 do .4: Z_old=2.304756859, Z_fresh=.866543812, Z_cross=−.746641094, zbroj Z=2.424659577. Stari dio od t=0, bez resetiranja. U fizičkoj interpretaciji tlak, deformacija, promjene modalnog prijenosa i difuzija zajedno mijenjaju zakrivljenost Y. Iz promašaja ne slijedi postojanje jedne jedine odvojene 'krivnje' ili zatvorene skalarne varijable.

## Visoke kontrole, svi FAIL ostaju

Krajnje relativne H² razlike: 24/32 .0626902, 32/48 .0091093, 48/64 .000329218, 64/80 7.31552e-6: FAIL. Na višem paru N80/N96 pri t=.4 **2.99287e-7**; N80 .005/.0025 **6.98397e-9**. Svi zajednički spremljeni presjeci 0,.1,.2,.3,.4 prolaze 1e-6 za taj par (high_controls.json). To je uzorkovana numerička H² kontrola istog periodičkog pokusa; ne tvrdi se strogi intervalski PASS niti kontinuumski dokaz. Raniji neuspjesi ne brišu se. Prvo pokretanje 48/64 JSON serijalizacije nije uspjelo zbog np.int64; ispravak je samo serijalizacija izlaza, fizikalna evolucija ponovljena nepromijenjena. Logovi neuspjeha u arhivi.

Neovisno ponovljen i originalni CORE egzaktni fazni par iz integracija/exact.py (s fiksnom K tablicom, bez pretraživača): isti puni drugi i treći korelacijski Fourierovi tenzori i prva derivacija drugog reda, isti spektar tlaka, delta Z''=-18 za NEMESIS. core_phase_exact.json sadrži cijeli racionalni izlaz; to je stvarni konačni algebrajski kontratest opažljivosti, ne rezultat globalne regularnosti.

## Reprodukcija

Python 3, NumPy/SciPy/SymPy. 
```sh
python exact_initial.py
python replay.py 24 .005
python replay.py 32 .005
python replay.py 48 .005
python replay.py 48 .0025
python replay.py 64 .005
python fast_control.py 80 .005
python fast_control.py 96 .005
python fast_control.py 80 .0025
python compare.py
python core_phase_exact.py
```
Data archive contains every diagnostic JSON, high control table and serialization FAIL logs. Full state files (large) can be regenerated; no user private material is published. Globalna regularnost otvorena.
