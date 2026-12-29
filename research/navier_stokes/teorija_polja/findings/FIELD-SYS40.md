# FIELD-SYS40 · Dinamika opažanja i prvih dosega

29. 12. 2026. · DRNAS 4.0.1 · RESEARCH_ONLY · R³ OPEN

[Rukopis s izvodima](../sustavi_4_0/integracija/sustav.pdf) · [Registar ovisnosti](../sustavi_4_0/integracija/REGISTAR.md) · [Reprodukcija i parametri](../sustavi_4_0/integracija/README.md) · [Manifest](../sustavi_4_0/integracija/manifest.json)

**Podrijetlo.** Početni main fd084baac50380fdbc3a938238142e165fa9bc28, protokol a85d15a, prognoze a9e193d, mjerenja acab30f3780d3e37e2e1109989eccfed16cdb7b8. Naknadni neovisni audit 49f96b903c1bc79ed00bb883eb20163a5dc85754 uključen je uz usporedbu na svih 15 primarnih spektara i provjeru njegovih racionalnih derivacija redova 0–5. PDF od 16 stranica ima SHA-256 e1a3ade0fdde40b59a923735c3aa78b2eccfa312050c5b1688e907a35661bc8a.

**Domena.** Puna nestlačiva 3DNS bez vanjske sile, $\nu>0$. Glatki prefiksi na torusu uz prostorne sredine ili u cijelom prostoru uz konačnu energiju, dovoljno opadanje i fizičke integrale. $U=2E$, $Z=\|\nabla u\|_2^2$, $A_2=\|\Delta u\|_2^2$, $Z'=2(P-\nu A_2)$. Isti rad ispisan u više bilanci računa se jednom. Cijela rezerva $3D_3/4$ je sačuvana.

## FIELD-SYS40-OBS · Egzaktni protuprimjer

Novi par s $\nu=35/5631$ ima $(U,Z,A_2,P)=(10.51,23.59,56.31,0.35)$ na oba početka. Izjednačeni su spektar tlaka, sve dvotočkovne korelacije brzine i njihove prve derivacije te sve trojne korelacije brzine. Razlikuju se faze četiriju modova. Puna racionalna konvolucija na str. 3 daje $Z'=0$, $Z''_+\simeq14.864608$, $Z''_-\simeq-3.135392$ i razliku −18 iz −22, +4 i 0. [Egzaktne vrijednosti](../sustavi_4_0/integracija/results/exact.json). Neovisni račun preko tlaka i vrtložnosti za oba para odstupa najviše za 2.14e-14. Najveći relativni prostorni defekt završnog polja u dodatnom testu 36 prema 48 iznosi 9.19e-8 u H². Minimalan zatvoren skup opažanja ostaje otvoren.

## FIELD-SYS40-MAP · Egzaktna redukcija i uvjet

Na prvom dosegu $Z_j=2^jZ_0$ prati se profil s memorijom i oba sata. Bilanca str. 5 eliminira rad četvrtog reda uz rub $\Delta(a_M/3)$ gdje je $a_M=\nu^4 A_2/M^3$. Potrebno je odozgo ograničiti $\int\mathcal J_s\,dt+\int\mathcal C\,d\ell$ od početka do neograničenog podniza prvih dosega. Str. 8 dokazuje uniformnu sumabilnost kvadrata kritičnih polunormi naslijeđenih dijelova po dyadičkim pojasevima. Ostaje odgovarajući zbroj novih Duhamelovih integrala, uz puni projicirani nelinearni član. Za zaključak o nastavku vrijede hipoteze Sereginova teorema 1.1 na R³ sa str. 5. Nema univerzalne gornje ograde.

U [arhivi prijelaza](../sustavi_4_0/integracija/results/transition.json) provjereno je 45 polja, jedan numerički prihvaćen doseg i tri diskretizacije. N320 pri $\nu=10^{-8}$ u 0.06079715862989426 daje promjenu pohrane 116.69803233 i rezidual −0.000354795 uz zajednički faktor $\nu^2$. Nema opaženog sljedećeg prijelaza. Iz jedne etape ne slijedi zaključak o beskonačnom nizu.

## FIELD-SYS40-MIX i FIELD-SYS40-RET · Negativne kontrole

Linearna prognoza preokreta MIX u 0.322921 promašila je. U 0.4 na mreži 48 integralni Taylorov ostatak reproducira razliku u $Z'$ uz defekt 2.4e-9. Prostorni defekt polja na osnovnim mrežama ostaje 0.062690. [Račun ostatka](../sustavi_4_0/integracija/results/mix_remainder.json).

Pri povratku s tlakom u 12.8 prostorni defekt H² je 1.319023, na finijem paru 1.408274 uz prag 1e-6. Zgusnuta i pomaknuta kvadratura na istoj putanji half stoga je dijagnostika. Na pomaku A uz promjenu razmaka 0.04 na 0.02 defekt JF2 mijenja se od −0.085031 do +0.067149. Oba traga i posljednji rub su sačuvani. [Bilance](../sustavi_4_0/integracija/results/return_ledger.json). Izvorna negativna kontrola ostaje FAIL.

**Verifikacija.** Izvršen je [nativni profil full](../sustavi_4_0/integracija/results/campaign.json). CORE provjerava konačne CNF instance, GENESIS eliminaciju međučlanova, NEMESIS traži protuprimjere, CAPTURE bilježi 45 od 81 uzorka, NHC ovjerava polinomne tvrdnje. Galerkinove evolucije, arhivski skalari i kontinuumski izvodi odvojeni su u registru. Nema prijenosa u dokaznu memoriju.

**Sljedeći zadatak.** Na istim vremenskim rezovima tražiti uniformnu gornju ogradu sume novih doprinosa sa str. 8, uz zadržavanje svih predznaka Gramovih članova i završnog ruba. Potrebna je zasebna prostorna konvergencija 3D povratka prije tumačenja vrijednosti JF2 i R5 na kontinuumu.
