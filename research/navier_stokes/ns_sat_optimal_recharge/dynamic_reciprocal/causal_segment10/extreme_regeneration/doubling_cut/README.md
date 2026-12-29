# DRNAS • potpisani rad kroz sva udvostručenja do istog reza

**Otvoreno.** Za puni neforsirani 3DNS na $\mathbb R^3$, $\nu>0$, nije dokazana gornja ograda $\Gamma(t_J)\le C\nu^2[1+\log(1+J)]$ ni na neograničenom podnizu svake hipotetske singularne grane. Za proizvoljni fiksni K ostaje otvorena i neovisna ograda $N_K(t_J)=O_K(\log(1+J))$. Status globalne regularnosti se ne mijenja. Rezerva $3D_3/4$ je cijela. Početna referenca je [f745927](https://github.com/Frane12/DRNAS-GENESIS/commit/f74592733e98d5da50911ff3802e24677aedb6d4).

| Izvod | Provjerljivi rezultat |
|---|---|
| [Trzaj JF1–JF4](JERK_FEEDBACK.md) · [Povrat i rubovi](jerk/RECHARGE.md) · [Mjerenja](jerk/README.md) | Nužan povrat vremenskog kvadrata na svim rezovima i provjera na prvom udvostručenju |
| [CORE, (1)–(5)](CORE.md) | Cijena brzih etapa, terminalna razlika, memorija, usporedba s I i uvjet tipa I |
| [GENESIS, (6)–(9)](RENEWAL.md) | Test cijelim završnim poljem, toplinsko nasljeđe, obnova u pojasu i jedan spektralni test do reza |
| [Dugi boravci, (10)–(17), (21)](BALANCE.md) | NB1/NB2, kinetička projekcija na nepovezanim rekordima, rad izvan rekorda i zajednička gornja ocjena |
| [Razlike brzine, (18)–(20)](INCREMENTS.md) | Neovisna nužna cijena svih etapa, izvor na ograničenim starostima i razmacima |
| [Minimalni sat, (22)–(23)](CLOCK_GAP.md) | Eksplicitno isključen raspon K i strogi razmak za cijelo udvostručenje |
| [Promjena pozitivnog dijela, (24)–(27)](REPETITION.md) | Uniformni gubitak korelacije na bliskim brzim rekordima |
| [Ukupna aktivacija, (28)–(33)](SWITCHES.md) | Potpisani integral do istog reza i ograda malog pozitivnog dijela |
| [CORE provjere](REPEAT_CHECKS.md) · [Kod](check_repeat.py) · [Rezultati](repeat_checks.json) | Neovisni računi i test ponovljenog povratka |
| [NEMESIS](NEMESIS.md) · [Protokol](PROTOCOL.md) | Jedno prihvaćeno periodičko udvostručenje s punim poljima, provjere koraka, rezolucije i kvadrature |
| [Rezultati](report.json) · [Stope](rates.csv) · [Raniji unos](lag.json) · [Provjere](verify.py) | Podaci za ponavljanje bez preuzimanja cijelih polja |

## Ponavljanje pozitivnog unosa kroz sve skale

Nastavak s [00394fe](https://github.com/Frane12/DRNAS-GENESIS/commit/00394fe5cd5b9766fcd18d75631ea2a75a451d5e) koristi samo puni NS i izvorni (20). Za $K\le K_H=2^{23}\pi^2\log(2)/27$ na $\mathbb R^3$ vrijedi **$N_K=0$**. Izvod (22) daje i strogi, nekvantificirani razmak minimalnog sata od vrijednosti dobivene optimalnom trenutačnom proizvodnjom. Te se konstante ne koriste za periodičke podatke.

Za veći K na kasnim rastućim rekordima s $d\ge\log(2)/(4K)$ dokazano je da se razlučeni pozitivni dio kubičnog unosa mora promijeniti. U (27) gubitak korelacije pri malom pomaku h u $\log X$ iznosi barem $c_K h^2$, uključujući optimizaciju po translaciji i normalizaciju amplitude. Preko konačne obitelji testova dobivamo
$$
 c_K N_K(t_J)\le C_K+\frac{4K}{\log 2}\log(1+J\log2)+\mathcal C_K(t_J).
$$
Zbroj $\mathcal C_K$ u (32) mjeri potpisanu promjenu aktivacije tih testova s punim učinkom mjere centara. Njegova gornja ocjena još je reda J. Prvi otvoreni korak je ograničiti ponovne povrate nakon gubitka korelacije. [Primjer u CORE reviziji](REPEAT_CHECKS.md) pokazuje zašto sama lokalna promjena oblika ne daje traženu učestalost.

## Što ograničava obnavljanje

Neka je $t_j$ prvi doseg $Z=Z_j=2^jZ_0$, $d\tau=Z^2dt/\nu^3$, $B_j$ taj sat samo na rastućim rekordima etape i $N_K$ broj dovršenih etapa s $B_j\le K$. U pojasu frekvencija reda $k_j=Z_j/\nu^2$ udio gradijenta prenesen toplinom iz $t_{j-m}$ ima gornju ogradu $2^{-m/2}\exp[-c_K(4^m-1)]$ u jedinicama $\sqrt{Z_j}$. Postoji unutarnji prozor rasta s nužnim pozitivnim unosom upravo u takav pojas. Isti prošli rad ne može se pripisati svakoj novoj etapi kao nova raspoloživa energija.

Nužna ocjena za sve brzine iz prvog izračuna, neovisna o $\Gamma$, glasi
$$
 c K^{-4/3} N_K(t_J)
 \le c\sum_{j<J}B_j^{-4/3}
 \le C_{\rm in}+\mathcal W(t_J)/\nu^2
 \le C_{\rm in}+C_S^4 J\log 2 .
$$
U (18)–(19) je $\mathcal W$ jedan potpisani integral kubičnih razlika brzine. Na svakoj kasnoj brzoj etapi barem polovica prirasta $\log2$ dolazi iz maske $Z=M,\ Z'>0,\ p_*-a\ge\log(2)/(4K)$. Na toj maski čak i nakon uklanjanja prevelike i premale toplinske starosti i prevelikog i premalog razmaka ostaje strogo pozitivan (20). Jednoliki prijenos nestaje. To ograničava ponovnu upotrebu istog ranijeg polja. Ostaje mogućnost novog nelinearnog prijenosa na sve manjim prostornim skalama.

**Prvi gubitak za broj** nastaje kada se ocijeni učestalost takvih prijenosa. Ocjena svakog integrala u (20) daje konstantu po etapi. Zbroj dopušta red J. Skalarni sat i kinetička jednakost sami ne mogu isključiti tu mogućnost. Primjerice, uz $Z'=2d_0 Z^3/\nu^3$, $d_0>0$, dobiva se
$$
 Z(t)=\frac{\nu^{3/2}}{2\sqrt{d_0(T_*-t)}},\quad
 B_j=\frac{\log2}{2d_0},\qquad \int_0^{T_*}Z\,dt=\frac{\nu^3}{2d_0 Z_0}.
$$
Uz dovoljno velik $U_0$ može se održati $U'=-2\nu Z$ i za dovoljno malen $d_0$ izabrati konstantni $a>0$ s $p_*=a+d_0\le C_S a^{3/4}$. To je provjera nedostatnosti skalarnih uvjeta. Nema konstruiranog NS polja. Za stvarnu granu s pretpostavljenom ogradom tipa I u CORE vrijedi $B_j\le4K_0^2$ i $\Gamma(t_J)/\nu^2$ reda J, samo uvjetno.

## Što ostaje u radu

Na istom rezu iz (21) slijedi $\Gamma(t_J)\le C_{\rm data}+C\nu^2 K N_K(t_J)+\mathcal H(t_J)$. U $\mathcal H$ ostaju svi rastući rekordi sporih etapa, vremena izvan rastućih rekorda **svih** etapa, rub s memorijom i plaćeni dio izvora. Na dugoj etapi $0<p_*-a\le\log(2)/B_j$ obuhvaća barem polovicu rekordnog sata. Iz (14)–(15) projekcijski i kinetički članovi na toj maski zajedno su $o(\nu^2 B_j)$ kad $B_j\to\infty$. To ne ograničava njihov zbroj na traženoj skali. Za sljedeći račun izravno mjeriti (17) na $\mathcal D_{t_J}$ i cijelom komplementu do istog $t_J$. Uvijek usporediti s (1). Samo na rekordnom kraju smije se staviti $\Gamma=I_R$ bez terminalne razlike.

Na prihvaćenim poljima obuhvaćen je samo $X=1\to2$ do $t_1=0.06079715862989426$. Uz unaprijed fiksni $K=10^{29}$ etapa je spora. Potpisani završni unos je $+37.47393433$, a $\Delta\Gamma$ po punom tenzoru $-1.11556319$ i po entropiji $-1.11653013$. Taj periodički test ne utvrđuje ponavljanje brzih etapa ni ponašanje na $\mathbb R^3$.

Sve provjere u ovom dodatku interne su ponovne izvedbe i reprodukcijski testovi. Nema vanjske recenzije ni formalne verifikacije univerzalne gornje ograde.
