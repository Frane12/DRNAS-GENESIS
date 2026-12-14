# RAW-SHELL-NS06 — zajednička maska i zamrznuti množitelj

14.12.2026. | NS05 CI završen. Lokalni četveročlani rastav provjeren. R³ OPEN.

## NS05 audit
[Run 49381353619](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49381353619) SUCCESS, job 151980579423; 32.264 egzaktne kontrole, 12 sintetičkih stanja, 96 arhivskih dijagnostika na 24 FT31-J stanja. Max defekt 3.122502256758253e−17 i operatora 1.6876710022427046e−15. Izvorni ZIP hashovi provjereni u CI; izlazni artefakt 16803727945 i digest iz Actions metapodataka, bez neovisnog preuzimanja izlaznog ZIP-a. [Log-derived audit](../evidence/RAW-SHELL-NS05/log_review05.json).

| K, Λ | max razlika dt | max razlika N | prostorne promjene predznaka / 8 |
|---|---:|---:|---:|
|4,20|6.70668e−6|.004240229|7|
|6,30|1.82110e−6|.005188686|8|
|8,40|6.24644e−7|.001295954|8|
|8,48|4.50623e−8|.000628154|0|

23/32 prostorne, 0/32 vremenskih promjena znaka. Predznak UV rada nije prostorno konvergirao. Ovo ne pobija asimptotsku lemu NS05: konačni Λ=5K ili 6K nije R³ granični izbor, a uzorkovanje je periodičko.

## Isti rad, egzaktna numerička dijagnoza
Za v, b=P_{≥Q}v, ℓ=P_[Q,Λ)v, definiraj Δ_j(v)=<W_j b,N(b)>−<W_j ℓ,N(ℓ)>, j=2K,K,K/2; D=(Δ_2K,Δ_K,Δ_K/2), a=(w,d,−P)/M. Tada R(v)=a(v)·D(v). D je ovdje vektor radova, ne viskozna rezerva. Dimenzije a: 1/energija; D: energija/vrijeme; R: 1/vrijeme.

Za f=fino polje, c=isto fino polje na zajedničkoj maski max|k_i|<32, n=grublja putanja, točno teleskopiranje:

    R_f − R_n = a_f·(D_f−D_c)
              + (a_f−a_c)·D_c
              + a_c·(D_c−D_n)
              + (a_c−a_n)·D_n.

Prvi član je uklanjanje modova uz zamrznuti množitelj i nazivnik, drugi adaptacija na istom polju, treći promjena zajedničkog polja uz zamrznute koeficijente c, četvrti završna adaptacija. Ovisi o redoslijedu; nije jedinstvena kauzalna dekompozicija. Filtrirano c nije samostalna NS putanja. Nema pretpostavke zajedničkog predznaka. Lokalno 8 sintetičkih trojki na 64³ (seed73,74), max defekt 2.168404344971009e−19; baza 2.1819568721270777e−17; prema neovisnom NS05 tenzorskom računu 6.938893903907228e−18. Nulta kontrola 8/8. Nisu nove DNS putanje ni dokaz konvergencije.

CI: 8 uparenih vremena, originalni 96fine/128fine ZIP + filtrirani 128 na masku 96; 32 rastava. Potvrditi sve ranije agregate NS05 po K,Λ prije zaključka. Ako ostaju promjene znaka na istoj maski, ne pripisivati sve spektralnom rezu. Zadržati sve predznake i iznose, usporediti dominantne doprinose. Nema nove DNS evolucije. Novi paralelni VORTEX-DECAY02 i njegov dokazni ledger su očuvani pri rebazu. Njegov uvjet o volumenu amplifikacije nije izjednačen s uvjetom prstenastog rada. H12, EXIT i R³ OPEN.

## Završni CI audit
Run [49382826640](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49382826640) SUCCESS, job 151985792352. 32 rastava, ukupno 23/32 početnih i 19/32 preostalih promjena predznaka na zajedničkoj maski. Po parovima (K,Λ): 7→3, 8→8, 8→8, 0→0. Zbroj apsolutnih doprinosa pokazuje da razlika zajedničkog polja dominira za K4/6, a izostavljeni modovi za K8; adaptivni članovi relativno su mali. To je dijagnostika ovisna o redoslijedu, ne kauzalni dokaz. Max defekt 8.673617379884035e−19; baza 8.370040771588094e−17. Izlazni ZIP digest samo metapodaci. [Log review](../evidence/RAW-SHELL-NS06/log_review06.json). Prostorna konvergencija i R³ ostaju otvoreni. Sljedeća obveza: pokušati iz egzaktne potpisane bilance omeđiti normalizirani rad rastućeg prstena bez pretpostavljanja budućeg maksimuma; pri numeričkom testu odvojiti stvarnu putanju od naknadnog filtriranja i ne ponavljati iste checkpointove.
