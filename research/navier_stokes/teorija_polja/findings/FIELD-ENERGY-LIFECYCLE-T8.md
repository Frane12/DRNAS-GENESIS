# FIELD — životni ciklus energetskog impulsa i mreža napajanja (11.12.2026.)

Dokumentacijski dodatak uz FT31-H/I/J i geometrijsko-energetsku sintezu. Ne zamjenjuje postojeće nalaze, ne mijenja runtime, rasporede ni dokaznu memoriju. Opći R³ ostaje UNKNOWN. Privatni EXIT03 nije predmet prijenosa. Izvori su lokalni reprodukcijski paketi iz razgovora; arhivi nisu binarno preneseni u repo. Provjerena je dostupnost/CRC i SHA256 16 prethodnih arhiva, pročitani pripadni nalazi, ponovno izvršen audit najnovijeg T8 paketa; nije ponovljena sva ranija DNS ili kompletna aritmetika.

## 1. Egzaktne bilance (za dovoljno glatka solenoidalna polja, bez sile)

e=|u|²/2, ∂t e+div((e+p)u−ν∇e)=−ν|∇u|². Za materijalni volumen V(t), E_V'=J_V−D_V, J_V=−∫_∂V p u·n+ν∫_∂V ∂n e, D_V=ν∫_V |∇u|². To je gradijentna dekompozicija; fizičko simetrično naprezanje daje drugi, ekvivalentan ukupni račun. Odvojene otvorene plohe mogu ovisiti o tlačnoj kalibraciji i okviru; neto rad zatvorene granice ne ovisi o aditivnoj konstanti tlaka. Kinetička energija ovisi o inercijskom okviru. Za D_V>0, B_V=J_V/D_V i E_V'=D_V(B_V−1). B_V<0: neto predaja; 0<B_V<1: neto primitak uz smirivanje; B_V>1: rast. To je trenutačni identitet, ne zakon trajnog smirivanja. J_V ne identificira samostalni par davatelj–primatelj.

Za ortogonalne Fourierove ljuske u_i: T_ij=−<u_i,(u·∇)u_j>, T_ij=−T_ji, E_i'=Σ_j T_ij−ν||∇u_i||². Ljuska nije materijalni volumen niti označeni komad energije. Za h=Q_K u, l=u−h, J=−<h,(l·∇)l>, H=−∫h·S_l h, E_h'=J+H−ν||∇h||². A_h=||h||₂ zadovoljava A_h'≤||Q_K P(l·∇l)||₂+(||S_l||∞,op−νK²)A_h. Samointerakcija visokih modova ne daje neto L² energiju istom sektoru. Interakcija dviju frekvencija <K/2 ne može izravno proizvesti ≥K; to nije stroga vremenska odgoda. Za E_h>0 vrijedi log(E_h(T)/E_h(t0))=2ν∫q_h(R_h−1)dt, q_h=||∇h||²/||h||², R_h=(J+H)/(ν||∇h||²). Nije zatvorena apriorna ograda.

G=||∇u||², P=||Δu||², I=<−Δu,N(u)>, G'=2(I−νP). q=P/G, s=I/G, R=I/(νP); q'_ν=−2ν Var_ω(|k|²)≤0. Ni q'_NL ni R'_ν nemaju opći fiksni predznak. Za stari Duhamelov doprinos toplinski faktor amplitude exp(−ν|k|²Δt). Potpisana projekcija starog doprinosa na trenutačno polje nije energijski udio: egzaktni translacijski smik daje protuprimjer interpretaciji dekoherencije kao stvarnog gašenja.

## 2. Numerička evidencija: skale, organizacija, obnova

| Lokalni arhiv (DRNAS_*.zip) | Bitan nalaz i granica |
|---|---|
| obrat_dinamika_pilot; ratio_dynamics_20261211 | N32/N48; 288 uzoraka i 24 polja; 18/18 krajnjih uzoraka silaznih prijelaza R'_NL<0<R'_ν. Treći obrat N48 8.3–8.4 nasuprot arhivskom N128 9.1–9.2: prostor nije konvergirao. |
| sustav_skala | N48 t=8.8 K12: 5.9691% E, 54.3201% G; dotok .06041815, disipacija .06070674. Apsolutni rep pada uz rast udjela u 62/104 parova; ne znači univerzalnu pravilnost. |
| odziv_skala | 104/104 uzorkovanih parova H/||h||²<ν||∇h||²/||h||². 11 intervencijskih putanja: sitniji rep relativno se brže vraća nakon uklanjanja; ne dokaz odgode/nužne stabilnosti. |
| prekid_lanca; mreza_napajanja | N48 uklanjanje ljuske 8–12 (5.807% ukupne energije) smanjuje trenutačni dotok ≥12 za 68.39%. U 18 putanja s jednakim gubitkom ukupne energije 5%, pad E repa na .4: .72%, 7.03%, 28.08% za tri zasebne ljuske. U diskretnoj pretrazi 24×1326 optimum ista ljuska; različiti relativni poremećaji, ne opći optimum. |
| prirodno_slabljenje; koherencija | Promjena organizacije ljuske bez velikog gubitka E može oslabiti dotok. U trenutku 9.2 unutarnji tangent čini 97.23%/81.36% pada omjera na N32/N48; mehanizam između mreža različit. 12 putanja relativnog pomaka ljuske, modalna E očuvana, početni dotok/disipacija pada 17% na N48; nakon .6 rep samo 1.29% ispod kontrole. Obnova je moguća. |
| memorija_sustava | Tri putanje; recentni Duhamelovi doprinosi imaju veću potpisanu projekciju na sitne skale. Nije energijska oznaka, ovisi o okviru. |
| zivotni_ciklus | N48 t8.8–10, ljuska ≥12 prima .07017184 i disipira .07198517, tj. 176.87% početnog E; gubitak zalihe 4.456%. Materijalne čestice: najvrtložnija četvrtina gubi prosječnu kvadratnu vrtložnost, ostali dobivaju; lokalni rad nije dovoljno točno zatvoren. |
| predaja_feedback; predaja_lanac | 24 tangentne provjere: amplitudni učinak davatelja negativan, primatelja pozitivan; zbroj pozitivan u 16, negativan u 8. Intervencija uz očuvanu ukupnu E može kratko povećati daljnji dotok i kasnije ga smanjiti. Ne jamči monotoni gubitak sposobnosti napajanja. |
| prirodni_relej | Tri prirodne putanje do 14; N48 najviša ljuska gubi 68.79% E. Integrirani dotok/disipacija po četirima prozorima .9650,.9013,.8340,.8214. Relativni prijenos susjednih ljuski nije monoton, N32 bilježi privremenu obnovu. |

## 3. Prostorni i materijalni impuls

Druga obitelj podataka: periodička kutija 16×8×8, lokalizirani početni rotor Gaussova potencijala A=1.4, σ=.85, centar (3,4,4), bez sile nakon t=0. Energija poremećaja u dosljednom inercijskom okviru. Ne radi se o točkastom trajnom izvoru, stlačivom valu ili neperiodičkom DNS.

prostorni_impuls: tri pune periodičke putanje do 4; vrhovi fiksnih odsječaka u okviru pozadinskog strujanja 0,1.2,2.4,3.7. To uključuje advekciju, nije dokaz predaje materijalnom susjedu.
materijalni_impuls: tri putanje, do 8192 čestice. N64 ν=.03, izvorni paket E 3.463137419→1.448569531, susjed .587629352→.369119278. Susjed primi neto .1538443, disipira .3720357; smiruje se dok prima. Daleki mali signali osjetljivi na kvadraturu.
materijalni_odziv: osam putanja do 4. N48×24×24 s 8192 čestice, ν=.015,.03,.06: izvor gubi 39.87%,58.22%,77.59%, susjed 18.01%,37.16%,57.53%; susjed u 81 uzorku po putanji ima J>0, J−D<0. Kumulativni J/D=.560875,.412529,.345528. Grubi Euler/niska ν slučajevi imaju preveliku čestičnu pogrešku, ne koriste se za lokalni zaključak.

## 4. Novi materijalni front do T=8

Tri nove stvarno završene pune periodičke putanje, N48×24×24, h=.05, 8192 čestice, ν=.015,.03,.06, uzorci svakih .1. Materijalne skupine označene početnom aksijalnom periodičkom udaljenošću d=|((x0−3+8) mod16)−8|, osam pojaseva [i,i+1). Ne predstavlja 3D radijalnu udaljenost. Pojas 0–1 predaje i gubi energiju u sva tri slučaja. Pojas 1–2 se smiruje u svih 81 uzoraka po slučaju, ali pri ν=.06 neto uvoz povremeno mijenja znak. Pojas 2–3: ν=.015 rast u svih 81 uzoraka; ν=.03 uzorkovani obrat (7.3,7.4); ν=.06 (4.7,4.8). Pojas 3–4 raste u svih 81 uzoraka. Nema intervalnog certifikata korijena, ni konačne brzine fronta: tlak je nelokalan i difuzija nema oštar front. Za zatvoreni materijalni unutarnji skup neto izlaz Q_d=−Σ_{i<d}J_i; komplement Σ_{i≥d}J_i. Njihova razlika je numerički defekt. Pri ν=.015 ostatak izvornog pojasa .04784, globalni granični defekt .03810. Fini pokušaji nisu dovršeni, pa nema prostorne/vremenske/čestične konvergencije do T8. Izvor: DRNAS_materijalni_front_T8.zip, SHA256 3ee01f080fb27ff4a7f00130f06775ee3c9cd1eba6acfac05411ce1b5beb92c0. Reprodukcija front.py 48 .05 32 .015 8 (ponoviti .03/.06), audit.py.

## 5. Sljedeća dokazna obveza

Pratiti zatvorene materijalne volumene i zajedničke deformirane plohe, razdvojiti tlak, viskozni granični rad i unutarnju disipaciju, provjeriti reciprocitet, Galilejevu invarijantnost relevantnih opservabli, Nanson i det F te zasebno N, dt, gustoću čestica i domenu. Za T8 posebno potvrditi oba obrata uz prethodno definirane tolerancije; ne koristiti nepotvrđene daleke signale. Testirati različite početne geometrije. Ne tvrditi da predaja energije automatski uzrokuje trajno smirivanje davatelja; može ponovno primati energiju. Kandidat za teoriju sustava: kumulativni budžet organiziranog napajanja, s nepovratnom disipacijom ali obnovljivom organizacijom; otvoreno je može li se kontrolirati kritični integral na svim skalama prije svakog konačnog T. Nema nove native Core provjere ili univerzalnog dokaza.
