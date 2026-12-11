# FT30-GND13 — racionalni certifikat filtriranog odziva pokretne čestice
11.12.2026. | nastavak GND12 i GND09-R. Egzaktne racionalne ograde za jedan zadani puni periodički NS primjer; zasebne plivajuće DNS kontrole. R³ UNKNOWN.

## 1. Novi početni podatak i opseg
Na T³=[0,2π]³ s normaliziranom L² normom, neforsirani nestlačivi NS, ν=1/2, Gaussov filtar ℓ=3/10, u0=(sin(y)/10+sin(2z)/30, sin(z)/15, sin(x)/20). X0=(π/2,0,0). Polje je solenoidalno, trodimenzionalno, nesimetrično u odnosu na Taylor–Greenov primjer, s nenultim projiciranim nelinearnim članom. Ima inverzijsku simetriju; ne tvrdi se generičnost niti proizvoljno slučajno polje. Filtrirana čestica ima nenultu početnu brzinu 0.04779987409166. Za q(t)=|curl(Gℓ*u)(X(t))|, X'=Gℓ*u(X), cilj je T_1%=inf{t≥0:|q(t)-q(0)|≥q(0)/100}. Ovo je relativni amplitudni odziv, ne logaritamski prag GND10, ne promjena predznaka β i ne nefiltrirana materijalna putanja.

## 2. Puni rezidual, bez odrezivanja
Referenca p(t)=Σ_{j=0}³ a_j(t/H)^j, H=1/20. a_j su točni racionalni imaginarni Fourierovi koeficijenti (8,24,56,144 nenultih modova). Puni Lerayev projektor i puna konvolucija za svaki koeficijent reziduala R=p_t-P(p×curl p)-νΔp, bez Q. Prva tri rezidualna koeficijenta egzaktno nula; dvije egzaktne kontrole advektivnog/rotacijskog oblika i solenoidalnosti/konjugirane simetrije. S≥sup||grad p||∞ iz Fourierovih zbrojeva. Relativna energija daje r(t)≥||u-p||₂, r(t)=exp(St) H Σ||R_j||₂ (t/H)^(j+1)/(j+1), uz r(0)=0. Za Leray–Hopfovo rješenje koristi se relativna energetska nejednakost iz GND09-R; filtrirano polje je kontinuirano u vremenu i prostorno Lipschitzovo zbog fiksnog zaglađivanja. Ne tvrdi se glatkoća nefiltriranog rješenja.

Referentna putanja je ravna Y=X0+ct, s racionalnim c dobivenim iz intervala početne filtrirane brzine. Ovdje nije potreban kubični kandidat jer su putanja i vremenski horizont kratki; egzaktna verzija GND12 Hermiteova postupka ostaje otvorena. Defekt g=c-v_p(t,Y(t)). Na koraku δ, integral |g|≤δ(|g0|+|g1|)/2+δ³M2/12, M2≥sup |d²v_p(t,Y(t))/dt²|. Uz L≥sup||grad v_p|| i LW≥sup||grad curl v_p||, z_next≤exp(Lδ)(z_old+δ C0 r(t_next)+integral |g|), eps=C1r+LW z. C0=14.361 i C1=58.628 provjereni racionalno za sve Fourierove modove Gaussova filtra, ne konačni rez. Vektorska chord ograda: minimum norme središnjeg linearnog segmenta između krajnjih intervala w_p računat racionalnom projekcijom, uz odbitak kutijske pogreške, δ²M2w/8 i eps; maksimum iz krajnjih gornjih normi uz iste potrebne ostatke. Time se kontrolira cijeli interval, ne samo uzorci. Eksponencijalne ograde iz pozitivnog reda do 40 i geometrijskog ostatka, trigonometrijske ograde iz Taylorova reda s ograničenim ostatkom, racionalno zaokruživanje prema van na 10^-14 (rezidualne norme 10^-12). Nijedan plivajući DNS rezultat nije dokazna premisa. Jedinice: r brzina, z duljina, q/eps T^-1. Skala ℓ fiksna.

## 3. Egzaktni lokalni rezultat
q0∈[.12767933232564,.12767933232565].
|korak intervala|strogi donji kraj T|strogi gornji kraj T|minimalna rana rezerva|kasna rezerva pada|
|---:|---:|---:|---:|---:|
|.001|.012|.013|5.38042092665e-5|4.55587155736e-5|
|.0005|.0125|.013|3.4067361865e-6|4.55588278136e-5|
Egzaktne rezerve finog računa 6813472373/2000000000000000 i 56948534767/1250000000000000, obje strogo pozitivne. Svi segmenti do .0125 strogo unutar ±1% prema intervalima. Na .013 gornji kraj q strogo manji od .99 q0. Stoga za zadani puni periodički NS i filtriranu putanju, pod navedenom relativnom energetskom nejednakošću, **1/80<T_1%<13/1000**. Kontinuitet q osigurava strogu gornju granicu. Nije tvrdnja o proizvoljnim početnim uvjetima ili globalnoj regularnosti. Oba racionalna pokretanja lokalno završena; zaseban CI/native Core nije pokrenut.

## 4. Neovisne numeričke kontrole (evaluacija, ne dokaz)
Puna nelinearna periodička Fourier-Galerkin RK4, 2/3 rez, isti u0, ν i filtrirana putanja, odvojeni prostorni i vremenski koraci.
|N|dt|prvi uzorkovani odziv|q(.012)|q(.013)|
|---:|---:|---:|---:|---:|
|16|.0005|.013|.1264569958322453|.12635627427428306|
|24|.0005|.013|.12645699583224532|.12635627427428310|
|24|.00025|.01275|.1264569958322453|.12635627427428306|
39/39 usporedbi krajnjih točaka grube racionalne ograde s DNS vrijednostima bez opaženih povreda. Uparene mreže/koraci nisu neovisni početni uvjeti. Nije potvrda kontinuumske konvergencije općenito. Visoka viskoznost i mali početni amplitudni podatak namjerno olakšavaju prvi nesimetrični certifikat; GND10/GND12 slučajno polje nije egzaktno certificirano.

## 5. Reprodukcija i kontrolna točka
DRNAS_FT30_GND13_rational_moving_response.zip, 13792 bytes, CRC PASS, SHA256 d836f98d2fce55a058d05b2b03080e49ab126ad24dfe4734c53b73f8b86c88f0. cert.py i prior_exact_tg.py, certificate_coarse.json/certificate_fine.json, dns.py/dns.json, audit.py, logovi. Reprodukcija: python cert.py (grubi račun, piše certificate.json); python -c "from cert import run,Q; run(step=Q(1,2000))" (fini račun); sačuvati rezultate pod odgovarajućim imenima; python audit.py provjerava racionalne rezerve iz JSON; za DNS vratiti grubi certificate.json pa OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python dns.py. Binarni ZIP lokalno isporučen, nije prenesen u repo. U ovom ciklusu pronađena i ispravljena pogrešno prepisana SHA256 GND12 ZIP-a: stvarni hash 372e3e266eafe756609ce5be048b3eab3abdc7a75b0a0f15b86f61f362cccc27. Ne mijenjati stare rezultate osim te metapodatkovne korekcije. Sljedeće: egzaktni Hermiteov segment i jače nelinearno polje, zasebna CI revizija, različite ν i ℓ, potom lokalizirani puni rezidual na R³. Puni PDF i runtime nisu mijenjani. R³ UNKNOWN.
