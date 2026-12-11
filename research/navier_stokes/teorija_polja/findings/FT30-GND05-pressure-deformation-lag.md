# FT30-GND05 — vremenska povezanost tlaka i deformacije
Nastavak FT30-GND04 (33769fff5dc5ded80270a51f81f10e23d49134c7). Reanaliza postojećih podataka; R³ UNKNOWN.

## Matematičko razgraničenje
U glatkom nestlačivom neforsiranom NS uz konstantnu gustoću i kinematički tlak, -Δp=∂i uj ∂j ui=tr(A²)=|S|_F²-|ω|²/2, gdje A=grad u, S=sym A. Periodički tlak s nultom sredinom (ili prikladni uvjeti na R³) određen je stanjem brzine u istom trenutku. U konačnom Galerkinovu modelu prethodnog pokusa izvor se dodatno projicira Q. Nema nezavisne evolucijske jednadžbe tlaka s konačnom brzinom propagacije u ovom modelu. Akustični odziv kompresibilnog fluida drugi je problem. Mjerljiv fazni pomak između funkcionala polja ipak je moguć zbog prostorne nelokalnosti, advekcije, promjena orijentacije i drugih članova bilance.
Za filtriranu dijagnostiku FT30, B_J=(ξ^T J ξ-a tr J)/m. Promatramo X=-B_L i Y=B_P, oba T^-1. Korelacija r(h)=corr(X(t),Y(t+h)) bezdimenzionalna; h>0 znači statističko slijeđenje tlačnog signala, h<0 prethodnost. Ne radi se o korelaciji samih tlakova i gradijenta, ni o dokazu uzročnosti, ni o vremenu propagacije tlaka.

## Audit arhive
Izvor DRNAS_FT30_GND04_stress_budget.zip SHA256 1a26b4b38a296a5a6c362722cb2e16b42afceb1fffba30c76ac3312fad1cf3ab, ZIP CRC PASS. Tri N24 putanje, dt=.01, izlaz .05, 24 čestice prate filtriranu brzinu, l=.30, t=0..1.2, |curl v|>=.2 u svim međutočkama. Stupci D 10 i 12. Shear kontrola izostavljena iz korelacije jer su doprinosi nula. Ne pokreću se nove DNS. Za svaki h=-.20,-.15,...,.20 Pearsonov r preko valjanih uparenih uzoraka; u primarnoj analizi oduzeta sredina po čestici na valjanim vremenima. Dodatno sirovi signal, prvi prirasti, rani/kasni podintervali (zasebno centriranje), i zajednički unutarnji oslonac valjan za svih devet pomaka.

| polje | ν | h max centrirano | r max | r(0) | h max sirovo | h max prirasta | h max rano/kasno |
|---|---:|---:|---:|---:|---:|---:|---:|
| TG | .02 | 0 | .742489 | .742489 | +.10 | 0 | 0/0 |
| random | .02 | -.05 | .452277 | .434972 | -.05 | -.05 | -.05/-.05 |
| random | .08 | -.05 | .639207 | .629525 | -.05 | -.05 | 0/0 |

Na zajedničkom osloncu (isti početni uzorci za svih devet pomaka), TG n=408: vrh 0, r=.676347; random .02 n=399: vrh -.05 r=.504389, r(0)=.471262; random .08 n=400: vrh -.05 r=.635476, r(0)=.628080. Maksimalni pomak samo po diskretnoj mreži, nije subuzorkovno određen. Sirovi TG vrh +.10 nije stabilan nakon centriranja i prirasta. Dva slučajna polja imaju isti početni seed, ne predstavljaju dva neovisna uzorka. Random .02 max spektralni rep .135819 iz GND04; njegova razlučenost je posebno ograničena. Korelacijski prozori i čestice nisu neovisni, nema statističke inferencije ni univerzalnog kašnjenja. Nije ispitana ovisnost o skali l jer postoji samo l=.30. Nema dokaza da tlačna sila reagira s fizičkim kašnjenjem.

## Reprodukcija i nastavak
Lokalni DRNAS_FT30_GND05_lag_audit.zip SHA256 787d9f7cdf9fcd1296f32d97d4cec21f1c328373bd8e2dcd24214a3f1cc8bac9, CRC PASS, sadrži audit_lag.py, common_support.py, results.json, common.json. Obje skripte primaju put izvornog GND04 ZIP-a kao argument; rezultati JSON na stdout. Binarni prijenos u repo nije izvršen. Bez promjene PDF-a, runtimea ili dokaznog ledgera; zasebni Core nije pokrenut. Sljedeći prioritet: ista viskoznost i različite početne strukture, više skala, gušći vremenski izlaz, kontrola prostorne rezolucije; testirati može li lokalni tlak iz trenutnog stanja predvidjeti budući B_L i beta_v bolje od trenutačnih kinematičkih pokazatelja, s nezavisnim putanjama i bez curenja budućih podataka. Globalna regularnost otvorena.
