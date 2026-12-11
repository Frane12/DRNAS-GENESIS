# FIELD-ROTATION13 — prostorni gradijent rotacije i materijalna geometrija (11.12.2026.)
Nastavak FIELD-JOINT12, v2.0 FT2-069/071/086/092/094/105/114/115/116. Izvor blob 062bf75ba540a1ac6d661a71812c6ec33bc2c3f4; inventura e9956e429ea46406301d2e5e05b1867e69126447 (333 blokova, ne potvrđenih formula). Referenca i zaštićeni registar nepromijenjeni.

## FR13-01: egzaktni operator
Za glatki neforsirani nestlačivi NS, konstantni ν>0, B=FF^T/tr(FF^T), G_k=∂_k B, W=Σ|G_k|², neka Y=Y_s+Y_a gdje Y_a=skew Y. Frobeniusov produkt X:Y=tr(X^T Y). Definiraj C_k=[B,G_k]=BG_k−G_kB (skew), ax(C)=(C32,C13,C21) uz C v=ax(C)×v.
Iz Acal(Y) u §5: za antisimetrični Y_a, K_{Y_a,B}(G_k)=[Y_a,G_k] i G_k:[Y_a,G_k]=0 po cikličnosti traga. Kompresijska kontrakcija s Y_a također nestaje jer (G_k:G_l) je simetrična. L_B(∂_kY_a)=[∂_kY_a,B]. Stoga Acal(Y_a)=−2Σ C_k:∂_kY_a. Za prostorno konstantni Y_a to je nula; nije tvrdnja o cijelom Wddot niti stvarnom globalnom krutom rotiranju konačnoenergetskog fluida.

## FR13-02: izravni most prema jednadžbi vrtložnosti
Za Y=−A²−H, skew(Y)=−(SΩ+ΩS)=[Sω]_×/2, gdje Ω=[ω]_×/2 i tr S=0. Tlak je simetričan. Zato
Acal(skew(−A²−H))=−2Σ ax(C_k)·∂_k(Sω).
Za Y=νΔA vrijedi analogno Acal(skew(νΔA))=−2νΣ ax(C_k)·∂_kΔω. Galerkinov R_W ostaje; analogni član za skew ∇r dobiva curl r. Nije energija; dimenzija oba člana L^-2 T^-2. Za prvu derivaciju ista algebra daje J_s,skew=−2Σ ax(C_k)·∂_kω. Ne tvrdi se da su ti izrazi literaturno novi.
FR13-03: |Acal(Y_a)|≤2(Σ|C_k|²)^(1/2)(Σ|∂_kY_a|²)^(1/2). C_k=0 ako B i G_k komutiraju. Ograda nema fiksan predznak i nije a priori kontrola viših derivacija.

## Stvarna ponovna analiza
Lokalno potvrđeni SHA256 prethodnog arhiva DRNAS_FIELD_JOINT12.zip fb3a04935271a2437f2ea77ef0d7d5827bec87371b3f1f425b0fec6c0a96314f; izvorni FULL_FEEDBACK06_64.zip b5717337651f4aaa9bbeaa18a0a7fdd493dfaf17796bc1b77f3d7c87d86712a0. Isti približno upareni N64 ν=.04 checkpointovi i materijalne oznake iz JOINT12 (ne identična diskretna putanja). Kvadratura padded96, interpolacija reda3 i reda5 kontrola pri t=.9; padded128 pokušaj prekinut vremenskim ograničenjem prije rezultata. Nema novog DNS-a. Svaki red 512 oznaka (ponavljanja kroz vrijeme); 5 dovršenih analiza, 4 vremena. Sredine nad oznakama, ne volumni integrali.
|t|simetrični P+N|antisimetrični P+N|ukupno|promjena znaka pri izostavljanju skew|udio |skew| u sumi |joint||
|---|---:|---:|---:|---:|---:|
|.30|3.168563664|.079233306|3.247796970|14.2578%|26.4423%|
|.90|−1116.049063|23.878118|−1092.170945|14.4531%|12.7248%|
|.95|−3352.340234|29.596404|−3322.743830|14.2578%|5.3397%|
|1.05|−4108.225049|−121.460184|−4229.685232|15.625%|6.2837%|
Pri .90 order5 skew sredina 23.930526, znakovi isti u agregatu. Max relativni L2 FR13-02 5.7405e-15, nezavisna FFT konstrukcija ∇(Sω) nasuprot 2ax(skew ∂Y), max 8.2505e-15; viskozna veza max 2.63e-15; bound višak 0. Usporedba s arhivom P+N do .8146% rel L2, Gfd kasno 5.13%; prostorna/vremenska konvergencija nije zatvorena. Sredina skew mijenja predznak, pojedinačni uzorci oba predznaka u svakom vremenu. Izostavljanje nije promjena NS jednadžbi.
4096 algebarskih kontrola (seed41313, SPD B, simetrični trace-free G, skew Y/dY): relativni defekt 6.25e-16, uniformni Y max apsolutni defekt 1.24e-14, višak 0. Egzaktni shear u=e^-νt sin y e_x, t=.8, ν=.04, 1024 točaka: viskozna formula defekt 7.72e-16, skew doprinos srednje −.0004352787. Shear P+N=0, W može rasti. Negativna kontrola: izostavljanje skew mijenja znak u navedenim stvarnim uzorcima, ne smije se koristiti kao egzaktna redukcija.
Ulazni spektri SHA256 .30 0c15bb97b9ffc620303850a63832a4315aece06c6deac0733f4f00a783eef91b; .90 20b5c1ab9f539bb0b1dee84851b648033586f25bef69dc6c728560ddeccd35d2; .95 651db061ffb4321bb650dd22383270dc8275ddf6b8fc0cc6b681af50e3a1ce19; 1.05 4675f088bd1e3830413a6edc6cdfc9ccdc40c78e6a04e893eedc1a1edfb7d785.
Reprodukcija: raspakiraj JOINT12, u field_joint12 dodaj rotation13.py iz DRNAS_FIELD_ROTATION13.zip; izvrši OPENBLAS_NUM_THREADS=1 python rotation13.py; zadnja padded128 kontrola u ovom ciklusu nije dovršena. ZIP CRC PASS, SHA256 056c151bf157fff385a58ed4355bf6a7f52aa908f9250d8724db96cfd9e42678; rotation13.py b97d7a8006bc24643fc71222230fbe3119221ae277bb6230d4edeeb76771c6ad; rotation13.json 202803563946cb598f41de801b0822ab3caffd783294a00e8120fa1eb6113642; log 4c5ada569a74b9d0fbbaa258870fa378e168be58a01df5cff0177f188b484ef1. ZIP u razgovoru, nije prenesen u repo.
Analitički IZVEDENO, numerički NEPOTPUNO; zasebni algebarski i FFT audit u istom izvršitelju, ne vanjska recenzija. Native Core NOT_RUN. R³ UNKNOWN. Sljedeće spojiti potpisane izvore s istim punim materijalnim putem i ∇curl r uz prostornu i vremensku konvergenciju kroz obnovu. Za stvarni fini 96/128 DNS još nedostaje potpuno upareni arhiv. Main, Work, raspored i dokazna memorija nepromijenjeni.
