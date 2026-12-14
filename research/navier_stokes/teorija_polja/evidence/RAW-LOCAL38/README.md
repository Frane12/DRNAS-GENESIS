# DRNAS CORE · LOCAL38

14. prosinca 2026. · Vremenski lokalna bilanca enstrofije na normiranom torusu

**Na H05 s 192 moda enstrofija strogo pada kroz cijeli ispitani prozor. Na H12 s 320 modova vrijedi isti zaključak kroz prvih 14 podintervala.** U dodatnom 3D kontrolnom primjeru enstrofija najprije raste, zatim postiže jedan maksimum i pada. Ograde se odnose na glatko rješenje uz pretpostavke i ispravnost izvedenih usporedbi. Za prihvat kao računalno potpomognutog dokaza potrebna je neovisna stručna revizija.

[Jednadžbe i izvod](DERIVATION.md) · [Osam proračuna](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49233854612) · [Dvije provjere zakrivljenosti](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49234092204) · [Sažeci poslova i SHA-256](results.json) · [Brojčani podaci](diagnostics.json)

## 1. Od ukupne bilance do svakog trenutka

Promatramo $Z'=P-\nu J$ gdje je $P$ proizvodnja enstrofije istezanjem vrtloga, a $\nu J$ njezin viskozni gubitak. [RELATIONS37](../RAW-RELATIONS37/README.md) utvrdio je da je na odabranim krajevima integral proizvodnje od početka pozitivan uz pad enstrofije. Novi izračun omeđuje **trenutačnu razliku** između proizvodnje i gubitka. Na intervalu gdje je $Z'<0$ slijedi $\int_s^t P<\nu\int_s^t J$ za svaki $s<t$ u tom intervalu.

| Ulaz | Ćelije s potvrđenim padom | Preostale ćelije | Kraj potvrđenog pada |
|---|---:|---|---:|
| H05, 128 modova | 111 | 17 neodlučenih | 5,419921875 |
| H05, 192 moda | 128 | 0 | 6,25 |
| H12, 240 modova | 12 | 116 izvan obuhvata | 25/48 |
| H12, 320 modova | 14 | 114 izvan obuhvata | 175/288 |

Na H05 sa 192 moda najveća gornja ograda $Z'$ je manja od −0,0005564. Na H12 s 320 modova manja je od −0,12166. To su različiti početni uvjeti i trajanja. Ovdje se upotrebljava nepromijenjena osnovna vremenska mreža. H12 i dalje ima otvoren ostatak prozora do $50/9$. Uža kontrola viših derivacija potrebna za donju ogradu prestaje ranije od jednostrane provjere pada.

## 2. Kontrolni primjer s pravim obratom

Da bismo ispitali prepoznaje li provjera i rast, odabrali smo zaseban početni uvjet na temelju prethodnog primjera na ljusci. Za $\nu=1/1000$ uzeli smo

$$
\begin{aligned}
u_0={}&(-1,2,1)\sin(2x+y)+(1,2,1)\sin(2x-y)\\
&+\tfrac14(0,1,0)\big[\sin(x+2z)+\sin(x-2z)\big]\\
&-\tfrac18(0,0,1)\sin(2y).
\end{aligned}
$$

To je solenoidalno polje koje ovisi o sve tri koordinate. Dodatni val odabran je nakon pregleda početnih derivacija. Ovaj primjer služi za provjeru metode. Ne pripada izvornom skupu HOLDOUT33.

Početne vrijednosti iz egzaktne konvolucije su $P(0)=1/4$, $\nu J(0)=2427/16000$ i $Z'(0)=1573/16000=0{,}0983125$.

| Modovi | Osnovnih koraka | Rast potvrđen do | Pad potvrđen od |
|---|---:|---:|---:|
| 128 | 30 | 0,0164 | 0,0171 |
| 192 | 30 | 0,0164 | 0,0171 |
| 192 | 60 | 0,0164 | 0,01705 |
| 320 | 60 | 0,0167 | 0,01675 |

Vremenski prozor je od nule do 0,03. Svaki osnovni korak dodatno je podijeljen na deset dijelova pri omeđivanju polinoma. Za strogu negativnost $Z''$ provjerene su dvije reference do vremena 0,018. Na 192 moda vrijedi $Z''<-5{,}4366$ na tom području. Time se isključuje višestruko presijecanje nule, dok iza tog područja ograda za $Z'$ ostaje negativna do kraja.

Naknadnom lokalnom provjerom dviju vremenskih točaka uz 320 modova dobivamo interval za jedini maksimum enstrofije u prozoru

$$
\boxed{0{,}0167039<t_*<0{,}0167289.}
$$

### Zašto iz rasta prelazi u pad

Na 192 moda do vremena 0,018 dobili smo $P'<-5{,}4336$ i $0{,}000918<(\nu J)'<0{,}002984$. Iz tih granica i intervala za $t_*$ slijedi

$$
0{,}999492 < \frac{P(0)-P(t_*)}{Z'(0)} < 0{,}999844.
$$

Više od 99,94 % smanjenja neto stope do nule objašnjava pad proizvodnje. Ostatak dolazi od malog porasta viskoznog gubitka. Sama viskoznost već na početku odvodi 0,1516875 jedinica enstrofije po jedinici vremena. Zato je za obrat dovoljno da proizvodnja padne na razinu tog gubitka.

U bilanci za derivaciju proizvodnje važan je Hessian tlaka. Iz lokalne dodatne provjere na 192 moda kroz isti vremenski odsječak slijedi

$$
\int \omega^\top(\nabla^2p)\omega-\|S\omega\|_2^2>4{,}353.
$$

To je usporedba dvaju prostornih integrala u konkretnom toku. Član tlaka ovdje nadmašuje pozitivni doprinos istezanja u jednadžbi za $P'$. Tlak pritom ne obavlja ukupni rad u jednadžbi kinetičke energije.

## 3. Zasebna numerička provjera

Lokalno su pokrenuta četiri Fourier–Galerkinova proračuna punih zadržanih 3D modova, RK4, strogi rez $3\max_i|k_i|<n$. Hessian tlaka i četverostruki produkti izračunani su na dvostruko široj mreži. Svi izračunani maksimumi nalaze se unutar gornjeg intervala.

| Mreža | Korak | Numerički maksimum u vremenu |
|---|---:|---:|
| 24³ | 0,001 | 0,01671637718 |
| 32³ | 0,001 | 0,01671637718 |
| 32³ | 0,0005 | 0,01671637718 |
| 48³ | 0,0005 | 0,01671637718 |

Prikazane znamenke služe usporedbi numeričkih putanja. Pouzdaniji raspon za puni problem je širi interval iz prethodnog dijela. Na 48³ u maksimumu se dobiva $P\approx\nu J\approx0{,}15172818$. Pozitivni član u $P'$ iznosi približno 18,50427, član s Hessianom tlaka ulazi s −24,71904, a izravni viskozni doprinos s −0,00243. Zbroj daje približno −6,21720.

## 4. Revizija i ponavljanje

Prvi pokušaj odabira 320 modova za kontrolu zaustavila je provjera broja modova jer je prvi rezidual dao samo 236. [Prvi zapis](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49233664650) ostaje vidljiv. Za veće skupove sada se radi dodatno rangiranje iz reziduala reference sa 128 modova. Svih osam konačnih poslova i dvije provjere zakrivljenosti prošli su. Provjereni su SHA-256 arhiva i izlaza, CRC, slijed radijusa te predznaci. Na 631 usporedivom vremenskom odsječku gdje postoji barem jedna donja ograda zajednički presjek nije prazan. To je kontrola konzistentnosti.

Iz ovog direktorija uz Python 3.12 pokreću se sljedeće naredbe. Za numeričke mreže potreban je i NumPy.

~~~bash
for key in H05-128 H05-192 H12-240 H12-320 Turn-128-30 Turn-192-30 Turn-192-60 Turn-320-60
do
  python3 rates.py "$key"
done
for key in Turn-128-30 Turn-192-60
do
  python3 curvature.py "$key"
  python3 pressure38.py "$key"
done
for key in Turn-128-30 Turn-192-60 Turn-320-60
do
  python3 locate.py "$key"
done
python3 direct38.py 24 30
python3 direct38.py 32 30
python3 direct38.py 32 60
python3 direct38.py 48 60
python3 merge38.py
~~~

[audit38.py](audit38.py) prima putanju do deset izvornih ZIP arhiva. [pressure38.py](pressure38.py) dodatno provjerava skalarne usporedbe na 85 decimalnih znamenki. Kontrola pogreške nasljeđuje prethodne analitičke pretpostavke i dio koda. Ovaj rad ne povećava broj različitih pokrivenih ulaza. Ciljano ostaje 6/12, izvorno 2/12. Opća regularnost na cijelom prostoru ostaje otvorena.
