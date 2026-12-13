# CORE-DYNAMIC-NEAR18 — egzaktni dinamički identitet i rafiniranje DNS-a
13.12.2026. Nastavak [CORE-DYNAMIC-NEAR17](CORE-DYNAMIC-NEAR17.md) i RAW-REVISION08. Status: egzaktni uvjetni identitet za glatki NS; numerička provjera na konačnoj periodičkoj Galerkinovoj mreži; R³ globalna regularnost OPEN/UNKNOWN. Nema admissiona.

## 1. Definicije i egzaktni izvod
Neka je u glatko solenoidalno rješenje neforsiranog NS, ν>0. U Fourierovu prostoru neka je V=P_(|ξ|≥K/2), W=clip((|ξ|²−K²)/(3K²),0,1), U=Vu, B=||U||²/2>0, q=<u,Wu>/(2B), g=(W−qV)u. Skalarni produkt je realni L², u DNS-u normalizirani prostorni prosjek. T f=Vf−U<U,Vf>/(2B) je ortogonalni tangentni projektor. Mjera μ ima gustoću |Û|²/(2B) (uz odgovarajuću Fourierovu normalizaciju); var=Var_μ(W). Vrijedi <g,U>=0 i ||g||²=2B var.

Za b=P_(|ξ|≥Q)u, N(u)=−P_Leray[(u·∇)u], N_b=N(b), N_a=N(u)−N_b, D=ν<g,|D_x|²u>/B, diferenciranje kvocijenta daje
q' = <g,u_t>/B = A_b + A_a − D,
A_j=<g,T N_j>/B, C_j=sqrt(2 var/B)||T N_j||, |A_j|≤C_j.
Za C_j>0 definiramo γ_j=A_j/C_j, a inače γ_j=0. Zato je
**q' = γ_b C_b + γ_a C_a − D**, |γ_j|≤1.
Ovo je potpisana dinamika relativne spektralne koncentracije, ne dinamika ukupne energije. γ_j je kutni faktor u Hilbertovu prostoru, nije fizički kut vrtložnih osi. Sve stope imaju dimenziju 1/vrijeme.

Za X=|ξ|² i nezavisnu kopiju X' vrijedi 2 Cov(X,W)=E[(X−X')(W(X)−W(X'))]. Monotonost i Lipschitzova konstanta W jednaka 1/(3K²) daju (X−X')(W(X)−W(X'))≥3K²(W(X)−W(X'))². Stoga D=2ν Cov(X,W)≥6νK² Var(W).
Ova donja ograda je egzaktna za navedene pretpostavke. Uvjet B>0 je bitan; kod B=0 potrebno je raditi s nenormaliziranim energijama. Nije dokaz da q'≤0.

## 2. Novi DNS rezultati (NEAR18)
Izvor: [GitHub Actions run 49125362792](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49125362792), head 10462cdc6cbe3d8832f37bddaac362aa8df81470. Izvršena skripta [run.py](https://github.com/Frane12/DRNAS-GENESIS/blob/10462cdc6cbe3d8832f37bddaac362aa8df81470/research/navier_stokes/teorija_polja/evidence/CORE-DYNAMIC-NEAR17/run.py), blob 26fdf4822ac16490b2afbb7c644244f1a533c2ea. Periodički T³, 2π, dealiased spektralni Galerkin, RK4, isti fazno odabrani nepovoljni početni uvjet seed=17, pert=.03, ν=.005, T=.65. Q=min(1.5(K/4)^(2/3),K/2) u jedinicama periodičkog pokusa. Dva DNS posla SUCCESS; native posao još IN_PROGRESS pri čitanju.

| veličina | N48, dt=.005 | N64, dt=.01 |
|---|---:|---:|
| max |q'−(A_b+A_a−D)| | 3.885780586188048e-16 | 3.3306690738754696e-16 |
| E(T) | .8482403039582072 | .8482242562147 |
| q4(T) | .3868226804178671 | .3867888929019577 |
| q8(T) | .05542359894677327 | .05540448475378582 |
| q16(T) | 1.0628541151089763e-5 | .00011347982816562683 |
| max γ_b, K4 | .7051072713955417 | .7051072730113596 |
| max γ_b, K8 | .9850463926948836 | .9842781627389635 |
| max γ_b, K16 | .31694000176061615 | .33719598285806035 |
| min D−6νK² var, K4 | .002311450286897717 | .0023114502868977153 |
| min D−6νK² var, K8 | 1.2185886373994965e-30 | 8.66894265384787e-30 |
| min D−6νK² var, K16 | 1.0367762308255752e-12 | 1.7957080076859486e-11 |

K=8 na N64, t=.65: A_b=.2709685779754578, A_a=1.3339834082444393e-6, D=.03496723877075703, q'=.23600267318810902. Pozitivna stopa potvrđuje da egzaktna disipativna ograda sama po sebi ne sprječava rast udjela. K4 q(T)>ρ=.0625; fiksna ograda q≤ρ nije općenito potvrđena. K8 max q=.05540448475378582 na N64 i .05542359894677327 na N48, ispod ρ u uzorkovanom intervalu, ne za sva vremena.

U odnosu na NEAR17 N48 dt=.01 (q4=.386822678928, q8=.0554235980687, q16=1.06285358e-5), vremensko rafiniranje na istoj mreži pokazuje blisko slaganje. N48/N64 q4 i q8 odstupaju malo, ali q16(N64)/q16(N48)≈10.68. Usporedba ovdje istodobno mijenja dt i N; prethodni N48 dt=.01 pomaže razdvojiti ta dva utjecaja, no N64 dt=.005 nije proveden. Visoke frekvencije nisu konvergirale. Max γ_b≈.985 na K8 isključuje pretpostavku malog univerzalnog faktora bez novih uvjeta.

Izvori numerike: [N48 log](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49125362792/job/151115773035), [N64 log](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49125362792/job/151115773148), artifact ID 16680488386 (n48fine), 16681027225 (n64). Ovdje su sačuvane vrijednosti iz logova; cjelovite ZIP-ove nisam ponovno preuzeo niti validirao. Rezidual identiteta je algebraička konzistentnost stopa na istom polju, ne neovisna procjena pogreške integratora ili kontinuumskog NS. Nema intervalnog certifikata ni dokaza konvergencije R³.

## 3. Otvorena dinamička ograda i nastavak
Potpisani rubni višak M_K=A_b+A_a−D je upravo q'. Ako je q(t0)<ρ i B>0, strogi M_K<0 pri svakom dosezanju q=ρ dovoljan je za izostanak uzlaznog prvog prolaza (nestroga verzija zahtijeva usporedbeni argument). To je uvjetna implikacija, ne potvrđena univerzalna premisa. Egzaktno vremensko pamćenje: q(t)=q(t0)+∫(A_b+A_a−D)ds. Cilj je apriorno omeđiti kumulativni potpisani višak ili dokazati vremensku dinamičku ogradu uniformnu u K, uz zasebnu kontrolu B→0, ne pretpostaviti γ mali ili zanemariti A_a. Sljedeće: native rezultat NEAR18, N64 dt=.005 i N96/N128 na istim koracima, unaprijed napunjeni repovi, nezavisni početni uvjeti, kontinuumski rezidual i intervalni audit. Tek potom istražiti R³ prijelaz i kriterij nastavka. Bez izmjena glavnog PDF-a ili solverskog koda u ovom zapisu.
