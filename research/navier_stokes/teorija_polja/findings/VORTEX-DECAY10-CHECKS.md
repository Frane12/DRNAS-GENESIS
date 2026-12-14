# VORTEX-DECAY10 · Kada se mijenja predznak rada tlaka?

14. prosinca 2026. · [Matematički izvod](VORTEX-DECAY10.md) · [Podaci i kod](../evidence/VORTEX-DECAY10/) · [Sažetak bilanci](../evidence/VORTEX-DECAY10/audit10.json) · [Prijelazi](../evidence/VORTEX-DECAY10/crossings10.json)

**U promatranom pokusu s obrnutom početnom brzinom unutarnji rad tlaka promijenio je predznak prvo za viši prag brzine.** Za $U=1{,}5$ promjena je zabilježena između $0{,}0555$ i $0{,}0570$, a za $U=1$ između $0{,}2295$ i $0{,}2310$. Na kraju tog pokusa energija se još uvijek nelinearno prenosila prema sitnijim prostornim skalama. Za izvorno početno polje unutarnji rad tlaka bio je negativan na oba praga na svim spremljenim presjecima.

![Dvije lokalne bilance tlaka i globalni prijenos na sitnije skale](../evidence/VORTEX-DECAY10/DECAY10.svg)

Točke su izračunati uzorci. Broj uz svaku označenu nulu dobiven je linearnom interpolacijom susjednih uzoraka. Donja krivulja predstavlja drugi integral i ima vlastitu skalu. Vrijeme je simulacijsko.

## Što znači „napajanje” u ovom pokusu?

Za izabrani prostorni prozor $\phi$ i glatki prag iz (5) koristimo prostorni prosjek na torusu, označen uglatim zagradama. Pratimo unutarnju snagu tlaka $W_U=\langle\phi p\,w(v/U)\,g\rangle$ i rubni doprinos $B_U=\langle p\chi(v/U)\,u\cdot\nabla\phi\rangle$. Njihov zbroj je $-\langle\phi\chi(v/U)\,u\cdot\nabla p\rangle$ u kontinuiranoj prostornoj bilanci. Zbroj ne ovisi o dodavanju prostorne konstante tlaku. Za odvojene članove koristimo tlak prostornog prosjeka nula.

U obrnutom pokusu na pragu $U=1$ unutarnja snaga u $t=0{,}3$ iznosi $-1{,}349\cdot10^{-4}$, a **nakon pribrajanja rubnog člana** ukupna snaga tlaka iznosi $+1{,}161\cdot10^{-4}$. Zbroj je pozitivan na svakom od 21 redovito spremljenog presjeka. Na višem pragu taj zbroj mijenja predznak već između $0{,}030$ i $0{,}045$. Na oba praga lokalna energija $\langle\phi\Psi_U\rangle$ opada po svim spremljenim derivacijama čak i tijekom pozitivnog rada tlaka.

Za prijenos prema sitnijim skalama mjerimo odvojeno

$$
\Pi_K=\sum_{|k|>K}\operatorname{Re}\left[
\overline{\widehat u(k)}\cdot(\partial_t\widehat u(k)+\nu |k|^2\widehat u(k))\right].
$$

Pozitivan broj označuje neto nelinearni dotok energije u modove iznad reza, prije odbitka viskoznog gubitka. Na svim spremljenim vremenima nakon početnog, za $K=2,3,4,5,6$, vrijednost je pozitivna u tri provjere obrnutog pokusa. Pri $t=0{,}3$ dobivamo $\Pi_3=0{,}123743$ i $\Pi_6=0{,}0019053$. U $t=0$ su $\Pi_5$ i $\Pi_6$ blago negativni. Ove globalne veličine ne lociraju prijenos u odabranom dijelu toka.

## Koliko se rezultat mijenja s rezolucijom?

| Mreža evolucije $n$ | Mreža integrala $M$ | Korak | Nula za $U=1{,}5$ | Nula za $U=1$ |
|---:|---:|---:|---:|---:|
| 32 | 72 | 0,0015 | 0,055884 | 0,230565 |
| 42 | 72 | 0,0030 | 0,055891 | 0,230572 |
| 42 | 96 | 0,0015 | 0,055887 | 0,230570 |

To su procjene između uzoraka na odabranim područjima promjene predznaka. Broj ispisanih decimala služi usporedbi. Ne jamči toliku točnost za kontinuirano rješenje i ne isključuje dodatne nule između presjeka.

## Cijela bilanca od 0 do 0,3

Za $n=42$, $M=96$ i korak $0{,}003$ prikazani su vremenski integrali sa znakovima iz jednadžbe (5). Sve vrijednosti u tablici pomnožene su s $10^6$. Znak početnog polja odnosi se na dvije evolucije naprijed u vremenu pri istoj pozitivnoj viskoznosti.

| Doprinos | $+u_0$, U=1 | $-u_0$, U=1 | $+u_0$, U=1,5 | $-u_0$, U=1,5 |
|---|---:|---:|---:|---:|
| Strujanje kroz rub | −478,236 | +143,868 | −11,048 | −1,983 |
| Tlak na rubu | +58,412 | +47,440 | +10,070 | +1,923 |
| Unutarnji rad tlaka | −184,210 | +62,076 | −29,496 | −12,030 |
| Difuzija kroz prozor | −108,526 | −120,200 | −4,355 | −4,811 |
| Disipacija | −1984,167 | −2062,385 | −155,973 | −157,362 |
| Korekcija odrezanih modova | +0,00077 | −0,00156 | −0,00010 | +0,000006 |
| Izmjerena promjena | −2696,728 | −1929,203 | −190,802 | −174,263 |
| Promjena umanjena za zbroj članova prije zaokruživanja | −0,00116 | −0,00086 | −0,00018 | +0,00012 |

Za $U=1$ u obrnutom pokusu unutarnji pozitivni rad tlaka iznosi oko 3,01 % apsolutnog iznosa disipacije. Zbroj svih dotoka ne uspijeva održati početnu energiju tog dijela polja. Na višem pragu ukupni je unutarnji rad negativan iako je na početku pozitivan.

## Metoda i provjere

- Torus $[0,2\pi)^3$, bez sile, $\nu=0{,}05$. Puno trodimenzijsko bezdivergentno polje ima 32 para početnih modova s kompleksnim fazama, sjeme 20261214, $\langle e(0)\rangle=0{,}5$. Nelinearnost se računa u rotacijskom obliku uz Lerayevu projekciju, pravilo $3\max_i|k_i|<n$ i klasični RK4. Ponovljena je ranija provjera COUPLED FILTER na $24^3$ i $32^3$. Razlike završne energije i srednjeg kvadrata gradijenta prema referentnim vrijednostima manje su od $10^{-12}$.
- Dijagnostika rekonstruira $(u\cdot\nabla)u$ iz gradijenata na zasebnoj mreži $M^3$ i tlak iz Poissonove jednadžbe. Prozor je $\phi=\prod_i[(1+\cos(x_i-c_i))/2]^2$, $c=2\pi(31,25,18)/32$, izabran u maksimumu početne brzine na $32^3$. Isti je u svim pokusima. Za $1<z<2$ vrijedi $\chi'(z)=630(z-1)^4(2-z)^4$. Integrali se računaju s pomoću nepotpune beta-funkcije. Kontrola derivacija konačnim razlikama dala je najveće apsolutno odstupanje ispod $2\cdot10^{-9}$.
- Ako je $P_n$ projekcija na zadržane valne brojeve, rezidual je $R=(I-P_n)((u\cdot\nabla)u+\nabla p)$. U bilanci dodajemo $\langle\phi\chi\,u\cdot R\rangle$. Maksimalni ostatak vektorske jednadžbe nakon te korekcije kroz osam provjera manji je od $4\cdot10^{-15}$. Na početku se pri zamjeni $u_0\mapsto-u_0$ mijenjaju predznaci advekcije i oba člana tlaka, a viskozni članovi ostaju jednaki.
- Provedeno je osam računanja bilance i tri dodatna računanja promjena predznaka na istom paru početnih polja. Kod izvornog polja na $32^3$ s korakom $0{,}003$ povećanje $M$ sa 48 na 72 smanjuje najveće trenutačno odstupanje bilance za $U=1$ s $5{,}32\cdot10^{-7}$ na $5{,}88\cdot10^{-8}$. Polovljenje koraka pri $M=72$ mijenja završnu energiju za manje od $3\cdot10^{-12}$. Na $42^3$ s $M=96$ za oba predznaka najveće odstupanje integrirane bilance kroz sve pragove manje je od $1{,}2\cdot10^{-9}$ u izvornim jedinicama. Integracija po vremenu koristi složeno Simpsonovo pravilo.
- Za provjeru rastava tlaka uzeto je $U_0=1/8$. Najveći izmjereni apsolutni tlak na najgušćoj mreži iznosi oko $1{,}2465$, dok je za $U=1$ visoki rez $H=8$. Visoki dio je u tim podacima prazan. Za $U=1$ srednji dio daje $-1{,}913\cdot10^{-5}$ i $+1{,}302\cdot10^{-5}$ integriranog unutarnjeg rada za izvorni i obrnuti pokus. Za $U=1{,}5$ srednji je dio također prazan.

## Posebna provjera visokog dijela tlaka

Da bismo izbjegli prazan visoki rez, u zasebnoj smo provjeri uzeli izvorno početno polje, $U=0{,}5$ i $U_0=0{,}25$, pa je $H=0{,}5$. Taj je izbor napravljen nakon pregleda raspona tlaka. Samo na tom jednom presjeku usporedili smo $\langle\phi p_H w g\rangle$ s $\langle(1-\chi)u\cdot\nabla(\phi p_H)\rangle$ koristeći Fourierovu derivaciju produkta u drugom izrazu.

| M | Izravno, puta milijun | Nakon integracije po dijelovima, puta milijun | Relativno odstupanje |
|---:|---:|---:|---:|
| 48 | −48,560 | −62,274 | 28,24 % |
| 72 | −63,388 | −62,942 | 0,703 % |
| 96 | −62,672 | −62,422 | 0,400 % |
| 128 | −62,602 | −62,582 | 0,0315 % |

Na $128^3$ je oko 5,1 % točaka istodobno u prijelazu brzine i iznad visokog reza tlaka. Ova [provjera predznaka i kvadrature](../evidence/VORTEX-DECAY10/high10.json) pokazuje i koliko gruba mreža može zavarati. Ona ne ispituje iščezavanje visokog dijela pri pragu koji ide u beskonačnost.

**Granica provjere.** Testirani su predznaci, bilance i osjetljivost na diskretizaciju za konačne pragove u fiksnom prozoru. U ovom pokusu nema opaženog atoma. Simulacija ne provjerava asimptotske granice (2)–(8) na $\mathbb R^3$, univerzalni poredak gašenja ni regularnost.

**Reprodukcija.** U [direktoriju s kodom](../evidence/VORTEX-DECAY10/) pokrenuti `bash reproduce10.sh`. Korišteni su Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0 i Matplotlib 3.10.8. Skripta obnavlja pojedinačne zapise, sažetke, CSV tablice i graf. Stupac loss u CSV-u sadrži pozitivni iznos koji se oduzima. U sažetku signed_integrals predznak je već primijenjen.
