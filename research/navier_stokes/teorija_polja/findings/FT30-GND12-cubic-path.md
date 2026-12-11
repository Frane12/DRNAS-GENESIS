# FT30-GND12 — kubična putanja i pooštrena ograda odziva
11.12.2026. | nastavak GND11. Analitički izvod i plivajuće evaluacije punog periodičkog reziduala; nisu egzaktni intervalni certifikati. R³ UNKNOWN.

## Izvod
Na svakom koraku δ koristimo kubičnu Hermiteovu krivulju Y koja spaja dva RK4 referentna čvora, s krajnjim derivacijama v_p(t0,Y0), v_p(t1,Y1). Čvorovi nastaju samo iz referentnog polinoma p, ne iz budućih DNS podataka. Neka g=Y'-v_p(t,Y) bude defekt putanje. Budući da Y''''=0, g'''=-(d/dt)^3 v_p(t,Y). Za brzinu, ubrzanje i jerk putanje omeđene s V,A,J, vrijedi
M3 >= ||v_p,ttt|| + 3||∇v_p,tt|| V + 3||∇²v_p,t|| V² + ||∇³v_p|| V³ + 3||∇v_p,t|| A + 3||∇²v_p|| V A + ||∇v_p|| J,
gdje norme označavaju sup po segmentu/prostoru, s operatornim ili većim Frobeniusovim normama. Derivacije Y' imaju kvadratne Bernsteinove kontrolne vektore b0=v0, b1=3(Y1-Y0)/δ-v0-v1, b2=v1. V=max |b_i|, A=2 max(|b1-b0|,|b2-b1|)/δ, J=2|b2-2b1+b0|/δ². Iz kvadratne interpolacije g na 0,δ/2,δ i ostatka s trećom derivacijom slijedi
integral_0^δ |g| <= δ[(|g0|+|g1|)/4+2|gmid|/3]+M3 δ⁴/192.
Dokaz: integrali apsolutnih Lagrangeovih baznih polinoma su δ/4,2δ/3,δ/4; integral |s(s-δ/2)(s-δ)|/6=δ⁴/192. Vektorski ostatak slijedi primjenom skalarnog ostatka na fiksnu jediničnu projekciju u smjeru pogreške u promatranoj točki. g0=g1=0 egzaktno za Hermiteove krajnje nagibe; kod ipak računa njihove norme. Jednostrana Lipschitzova ograda iz GND09 daje z_next<=exp(Lδ)[z_old+δ C0 r(t1)+integral |g|]. Uz puni r iz GND10, |q-q_p|<=C1 r+LW z. Za kontinuirani prag iz GND08 i linearni chord između krajnjih vektora w_p(t,Y(t)), ostatak je <=δ²/8 [||w_tt||+2||∇w_t||V+||∇²w||V²+||∇w||A]. Zadržava se puni rezidual i pogreška putanje između svih koraka, bez resetiranja. Jedinice g L/T, M3 L/T⁴, integral |g| L. Računske norme, FFT, RK4 čvorovi i eksponencijali nisu intervalno zaokruženi; ne tvrdi se da su numerički rezultati formalni certifikati.

## Izvršeni audit
Četiri nova izračuna ograde, isti GND10 nesimetrični seed 20261214, ν=.08, l=.3, H=.1, η=.01, referentni polinom reda4, fiksni segment .025, 24 čestice seed42. Ponovno izračunati referentni polinomi i puni 2N-padded rezidual, bez nove DNS: q učitan iz četiri postojeća GND10 NPZ-a. Na N32 δ=.0025 arhivski adaptivni segmenti su također .025. Sve četiri usporedbe: max razlika q_DNS=0 i r=0 na istim uzorcima. Jedina relevantna nova metoda je putanjski defekt i kontinuirani chord s ubrzanjem.
|N|δ|medijan z linearno|medijan z kubično|medijan eps linearno|medijan eps kubično|gornji kraj prije/poslije od 23|
|---:|---:|---:|---:|---:|---:|---|
|16|.005|.00336617669|.00314460807|.527481724|.514282856|6/8|
|24|.005|.00036342287|.00015051934|.0419646762|.0292000779|20/21|
|32|.005|.00021240015|.00000301076127|.0132142636|.000657881052|22/23|
|32|.0025|.00009584738|.00000272575669|.00622498288|.000640790280|22/23|
2496 valjanih uzoraka uključujući ponavljanja; 0 opaženih kršenja krajnje ograde pri toleranciji 1e-10, svi opaženi prvi uzorkovani odzivi s kandidatom gornjeg kraja unutar numeričkih intervala. Na N32 obje putanjske rezolucije 23/23, a 24. čestica ima isključen odziv kroz H prema plivajućoj ogradi. Medijan širine intervala .005 odnosno .0025. N32 δ=.005: z 70.55x manji, eps 20.09x manji. Ograda brzinskog polja nije promijenjena. Na N16 rezultat tek malo bolji; puni rezidual i dalje dominira. Nema novog neovisnog početnog podatka, ν ili l sweepa, egzaktne aritmetike ili native Core provjere. Ovo je kontrolirana usporedba metode, ne dokaz konvergencije kontinuuma.

## Reprodukcija
DRNAS_FT30_GND12_cubic_path.zip, 107454 bytes, CRC PASS, SHA256 372e3e266eafe756609ce5be048b3eab3abdc7a75b0a0f15b86f61f362cccc27. 
Izvuci GND10 ZIP u susjednu mapu ft30_gnd10, ovaj u ft30_gnd12; OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python cubic.py 32 .08 random .3 .1 4 .025 --sharp --full; ponoviti za 16,24; GND_DT=.0025 za 32; python audit.py. Sadrži kod, audit.json, četiri JSON/NPZ para i logove. Binarni ZIP lokalno isporučen, nije prenesen u GitHub. Sljedeće: intervalno zaokružiti puni rezidual i Hermiteovu putanju za jedan nesimetričan primjer, pa tek testirati nove neovisne podatke, viskoznosti i prostorne skale. R³ UNKNOWN.
