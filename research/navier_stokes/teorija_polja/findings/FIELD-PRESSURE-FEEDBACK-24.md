# FIELD-PRESSURE-FEEDBACK-24 — spontano tlačno poništavanje

## Status
Dijagnostička ponovna analiza 24 spremljena periodička polja, ne novi DNS i ne dokaz regularnosti na R³. Izvor: DRNAS_obrat_dinamika_pilot.zip, SHA256 26d60d48a4da6a4157a13e0f811761e0ebed11c2b2e84483c459e039c740a559. T³, L=2π, ν=0.003, t=8.8–9.5, 8 snimaka za N32 dt=.025/.0125 i N48 dt=.025. FFT zero-padding na 2N zadržava sve kvadratne izlazne modove trigonometrijskog interpolanta; nije povećanje fizičke rezolucije ulaza.

## Egzaktni identitet
A=∇u, S=(A+Aᵀ)/2, ω=curl u. -Δp=tr(A²)=|S|²−|ω|²/2. Razdvojeni izvori tlaka s uklonjenom sredinom (ukupni izvor ima nultu sredinu). P=-<ω·Hess p ω> označava tlačni doprinos I', ne palinstrofiju ni tlačni rad kinetičke energije. I=<ω·Sω>. Iz D_tω=Sω+νΔω i D_t S=−(S²+Ω²)−Hess p+νΔS, Ωω=0, slijedi I'=<|Sω|²>+P+ν<2Δω·Sω+ω·ΔSω> za glatki puni neforsirani NS. U diskretnom toku treba dodati učinak projekcijskog ostatka. Izračun punog trenutnog tangenta ne dokazuje buduću putanju.

## Rezultati
Na N48: aritmetički prosjek 8 snimaka: doprinos tlačnog izvora deformacije +47.831732, rotacije −61.964352, neto −14.132620. Prosjek 1−|P|/(|P_S|+|P_ω|)=87.1042%; 24/24 neto P<0; N32 fine prosjeci +35.565700, −41.179696, neto −5.613996; poništavanje 92.6836%. Za tri ulazne ljuske [0,8),[8,12),[12,∞), svih šest parova na svakom N48 polju ima negativan P (48/48), nema poništavanja tog skalarnog učinka između tih parova; norma grad p ipak manja od zbroja pojedinačnih normi. Ne poistovjetiti ta dva kriterija.

## Kritična kontrola Galerkinove projekcije
N48 prosječni doprinos <|Sω|²>=189.982620, P=−14.132620, ν-član −22.005235, puni I'=+153.844765; Galerkin I'=−1.342422; korekcija −155.187187. N32 fine puni +139.296770, Galerkin −1.177141. Svi 24 puna trenutna tangenta pozitivni; N48 svih 8 Galerkin negativni. Velik projekcijski učinak: grubi podaci ne podržavaju tvrdnju da tlak uzrokuje obrat punog NS. To nije dokaz da bi fina evolucija porasla. Maks. relativni defekt zbroja izvora 5.45e−16; aps. fizički vs Fourierov tlak 3.56e−15; aps. identitet punog tangenta 1.43e−13; Galerkin tangent vs spremljeni I_n+I_v <4e−13. Provjera aritmetike, ne konvergencije. N i dt kontrola ne potvrđuju prostornu konvergenciju. Native Core nije pokrenut. R³ UNKNOWN.

## Reprodukcija i sljedeći korak
Lokalni paket DRNAS_pressure_feedback.zip, SHA256 acf59d8a0f0c08b467d9499c6c17a7d326c079e9396dc0a2cb455f1aa312a674, sadrži audit.py, results.json, README.md, run.log. Paket nije objavljen ovim commitom. Raspakirati izvorni pilot, python audit.py /put/do/DRNAS_obrat_dinamika. Sljedeće: ponoviti isti tangent i analizu tlačnih izvora na N96/128 sa spremljenim poljima, provjeriti nestaje li projekcijska korekcija i kakav je neto učinak. Bez vanjske pobude ili izmjene polja.
