# FT30-GND11 — viskozna apsorpcija punog reziduala
11.12.2026. | nastavak GND10 (8213a16e6229efb83e3260404da90029feadb8df). Egzaktni analitički izvod i plivajući audit. R³ UNKNOWN.

## 1. Izvod
Za solenoidalnu referencu p s punim rezidualom R, e=u-p, S>=max(0,sup lambda_max(-sym grad p)), podijeli R=R_L+R_H, gdje R_H ima nultu sredinu na T³ (na R³ zahtijevamo pripadnu homogenu H^-1 normu). Podjela nije nužno samo prostorna frekvencijska: u računu R_H je dio odbačenih modova, R_L ostatak. Cauchy, dualnost H^-1/H^1 i Young:
|<R_H,e>| <= nu/2 ||grad e||² + (1/(2nu))||R_H||_{dot H^-1}².
Iz relativne energije:
y' + nu||grad e||² <= 2 S y + 2 a sqrt(y)+b²/nu, y=||e||², a=||R_L||₂, b=||R_H||_{dot H^-1}.
Neka A(t)=integral_0^t a, J(t)=integral_0^t b²/nu. Nakon množenja s exp(-2St) i odbacivanja disipacije, Z=exp(-2St)y zadovoljava Z'<=2 a sqrt(Z)+b²/nu jer S>=0. Usporedna funkcija W=(sqrt(r0²+J)+A)² ima W'>=2a sqrt(W)+b²/nu i W(0)>=Z(0); dokaz regularizacijom korijena pri nuli i skalarnom usporedbom. Stoga
r(t)=exp(St)[sqrt(r0²+J(t))+A(t)] >= ||e(t)||₂.
Vrijedi i za komadno kontinuirane glatke reference uz propagaciju početne pogreške, bez korištenja budućeg DNS. Za R_L i R_H polinome, A<=sum a_j t^(j+1)/(j+1), J<=nu^-1 sum_{i,j} b_i b_j t^(i+j+1)/(i+j+1), gdje su a_j L² i b_j H^-1 norme koeficijenata. Ortogonalne Fourierove podjele dopuštaju odabir minimuma više zasebno valjanih ograda (i GND10 L² ograde); minimum je gornja ograda i monoton u t unutar segmenta ako su svi kandidati monotoni. Puni rezidual zadržan u svim kandidatima, nije ponovno odrezan. Isti argument za glatki R³ tok ako norme i sparivanje postoje; nema uniformne globalne kontrole nefiltriranog gradijenta.
Dimenzije (normalizirani T³): a L/T², b L²/T², J L²/T², r brzina, S T^-1. Za pojedini konstantni rezidual jedne frekvencije k, r0=0 i a=0, omjer viskoznog i L² doprinosa je 1/sqrt(nu |k|² h). Viskozni doprinos je manji kada nu |k|² h>1. To je egzaktan kriterij za taj jednostavni model, NE univerzalni kriterij za vremenski promjenjiv rezidual, niti vrijeme širenja tlaka. Pri nu=.08,h=.025 prag |k|>sqrt(500)=22.3607; kratki segmenti penaliziraju viskoznu L²-vremensku ogradu.

## 2. Stvarni audit
Izvor prethodni GND10 paket i lokalni kod full_adaptive.py; isti slučajni seed20261214, nu=.08, l=.3, H=.1, polinom reda4, fiksni segment .025, izlaz .005, 24 čestice seed42, eta=.01. Ponovno izračunati samo referentni polinomi, puni 2N-padded rezidual i putanjske ograde; referentni DNS q tragovi učitani iz postojeća tri fiksna GND10 NPZ-a, ne ponavlja se DNS. Uspoređene vrijednosti q0 i broj vremena; svi q tragovi identični arhivi (max razlika 0). Dvije nove evaluacije po N=16/24/32: (A) R_Q u L², cijeli R_perp u H^-1, konzervativnija formula exp(St)(r0+A+sqrt J); (B) minimum GND10 L² i novih oštrijih gornjih ograda iz §1, R_H=odbačeni modovi s |k|>=8,12,16,20,24,28,32 ili svi odbačeni modovi. Nema budućih DNS podataka u referenci ili izboru ograde. Sve normativne procjene plivajuće, nisu intervalno certificirane. Rezidual nulte frekvencije nije u R_H.
|N|r(H) GND10 L²|r(H) A|r(H) B|medijan eps A|medijan eps B|gornji kraj L²/A/B od 23|
|---:|---:|---:|---:|---:|---:|---|
|16|.00557682676754|.0190952468520|.00557682676754|1.82909805|.52748172|6/0/6|
|24|.000344131031106|.000912082432753|.000344131031106|.09271959|.04196468|20/20/20|
|32|8.14177103418e-6|1.52426997981e-5|8.14177103418e-6|.01379543|.01321417|22/22/22|
6 novih evaluacija ograde, 3024 krajnja uzorka (21*24*6), 0 opaženih povreda (tolerancija 1e-10), ne neovisni DNS pokusi. A / L² završni r omjeri 3.424,2.650,1.872. Svi 12 segmentnih omjera sqrt(J)/integral||R_perp||₂ >1 (1.9449–3.8773). B završna poboljšanja r samo na razini zaokruživanja (relativno <6e-15); nema praktične prednosti. Na N32 eps se mijenja marginalno na unutarnjim vremenskim točkama, ali isti broj odziva. Ne interpretirati negativan rezultat kao neuspjeh viskozne fizike: samo ova gornja procjena na ovom toku/horizontu. Nema nove nezavisne DNS, viskoznog ili skalnog sweepa, intervalne aritmetike ili Core kampanje.

## 3. Reprodukcija
DRNAS_FT30_GND11_viscous_residual.zip, 135582 bytes, CRC PASS, SHA256 9a7ca28677f734985c7ef3b671455c733088942966d4db4f1a943066018c498f. hybrid.py, 6 JSON/NPZ parova, 6 logova. Izvuci GND10 ZIP u susjednu mapu ft30_gnd10, ovaj ZIP u ft30_gnd11. OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python hybrid.py 16 .08 random .3 .1 4 .025 --sharp --full --hminus (N=16/24/32); --split umjesto --hminus za B. Originalna referentna DNS evaluacija iz GND10, ne ponovno računana. Binarni ZIP lokalno isporučen, nije prenesen u GitHub. 
Sljedeće: sačuvati minimum metoda, ne forsirati H^-1 na kratkim segmentima. Pooštriti putanjsku ogradu višerednom referentnom krivuljom, intervalno verificirati puni rezidual i testirati druge ν, l, seedove; alternativno zadržati viskoznu disipaciju u vremenskom komparatoru umjesto grubog segmentnog Younga. Ne tvrditi globalnu regularnost. Glavni PDF i runtime nisu mijenjani.
