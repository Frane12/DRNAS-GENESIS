# FT30-GND14 — amplitudno-viskozni pregled egzaktnih odziva
11.12.2026. | nastavak GND13. Racionalna evaluacija punog periodičkog NS reziduala na fiksnoj skali. R³ UNKNOWN.

## Metoda i opseg
Zadržan je GND13 početni oblik u_*=(sin(y)/10+sin(2z)/30,sin(z)/15,sin(x)/20), X0=(π/2,0,0), Gaussov filtar ℓ=.3 i relativni prag amplitude 1%. Uzimamo u0=A u_* s racionalnim A>0 i ν>0. Isti provjerivač cert.py, parametriziran A,ν,H,δ, koristi kubični vremenski polinom brzine i ravnu referentnu putanju, puni Lerayev projektor i punu konvoluciju reziduala bez odrezivanja. Nije egzaktna Hermiteova metoda GND12; ne uvodi se nova PDE tvrdnja. Na T³ normirana L², s relativnom energijskom nejednakošću i fiksnim zaglađivanjem iz GND09-R/GND13, intervali vrijede za zadani Leray–Hopfov tok, pod valjanošću implementiranih racionalnih normativnih ograda. DNS nije dokazna premisa. H=.05 ili .1, δ=.001 osim A=2,ν=.5 gdje δ=.0005. Iz JSON neovisno provjerene sve rane segmentne i kasne krajnje racionalne rezerve; sve strogo pozitivne. Nije zasebno neovisno implementiran puni checker.

|A|ν|strogi donji kraj T_1%|strogi gornji kraj|min rana rezerva (približno)|kasna rezerva (približno)|
|---:|---:|---:|---:|---:|---:|
|2|.5|.012|.0125|4.44715e-5|5.37908e-5|
|2|.25|.023|.024|2.70529e-5|7.23087e-5|
|4|.5|.011|.012|2.71207e-4|1.44254e-4|
|4|.25|.021|.022|4.74618e-5|1.57866e-4|
|4|.125|.036|.037|5.37358e-6|7.95789e-5|
|4|.03125|.075|.078|4.49024e-5|1.07145e-5|
|8|.125|.027|.029|2.53568e-4|2.78348e-4|
|8|.03125|.046|.049|3.82810e-5|1.63675e-4|
|8|.0078125|.055|.059|4.96875e-5|3.55850e-5|
|16|.03125|.025|.028|6.88278e-4|3.77397e-4|
|1|.03125|.1|nije utvrđen|3.89236e-4|—|

Jedanaest racionalnih izvršavanja, 463 segmentna zapisa. U deset slučajeva prvi odziv omeđen obostrano; u jedanaestom strogo nema odziva kroz H=.1. To nije neuspjeh provjerivača, niti tvrdnja da događaj nikada ne nastupa. Točne rezerve zapisane u audit.json. Za A16,ν=1/32 omjer A/ν je 256 puta veći nego u GND13, a najveći ispitani omjer je A8,ν=1/128 (512 puta). Omjer je relativna mjera inercije prema viskoznosti pri istom obliku i duljini, ne univerzalni kritični Reynoldsov broj. Egzaktno amplitudno skaliranje: u_A,ν(x,t)=A u_1,ν/A(x,At), p_A,ν=A²p_1,ν/A(x,At), X_A,ν(t)=X_1,ν/A(At), T_A,ν=T_1,ν/A/A uz isti fiksni filtar i relativni prag; za u_1 uz isti početni oblik. Ova relacija nije nova fizika, pokazuje da parovi A,ν ne predstavljaju nezavisne geometrije. Ne generalizirati na proizvoljna polja.

## DNS evaluacija
Na tri zahtjevnija para izvršen puni nelinearni periodički Fourier-Galerkin RK4, 2/3 rez, filtrirana brzina i čestica; N16/24 pri dt=.0005 i N24 pri dt=.00025. Nije DNS bez prostornih pogrešaka; zasebna numerička kontrola racionalne metode.
|A,ν|racionalni interval|N16 dt .0005|N24 dt .0005|N24 dt .00025|
|---|---|---:|---:|---:|
|4,1/32|(.075,.078)|.077|.077|.077|
|8,1/128|(.055,.059)|.057|.057|.057|
|16,1/32|(.025,.028)|.027|.027|.02675|
9 pokretanja, 495 usporedbi krajnjih točaka bez opaženih povreda; nisu neovisni početni uvjeti. Najveća razlika završnog q između N16 i N24 na navedenim parovima približno 6.96e-11; pri prepolovljenom dt N24 približno 4.44e-16 na završnom q (ne cjelovita prostorno-vremenska konvergencija). Nije demonstriran turbulentan režim, singularnost, uniformna ograda u ℓ→0, niti egzaktna kontrola GND10 slučajnog polja.

## Reprodukcija
DRNAS_FT30_GND14_amplitude_viscosity.zip, 63711 bytes, CRC PASS, SHA256 c739098b1454ef53ba6a82f049bff630b98649e87c408a0969a641aa4d3fd246. Kod cert.py, prior_exact_tg.py, sweep.py, dns.py, audit.py, 11 racionalnih JSON-ova, tri DNS JSON-a i logovi. Primjer python sweep.py 16 1/32 1/10 1/1000 a16v03125.json; OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python dns.py a16v03125; python audit.py (nakon svih 11 slučajeva). H i korak zapisani u svakom certifikatu. Lokalna isporuka, binarni GitHub prijenos nije izvršen. Nema zasebne Core/CI provjere, izmjene runtimea ili PDF-a. Sljedeće: neovisna geometrija, drugi ℓ i položaji, intervalna višeredna putanja, te pokus pri nižoj ν na jačem slučajnom polju; odvojeno kontinuum R³. Globalna regularnost R³ UNKNOWN.
