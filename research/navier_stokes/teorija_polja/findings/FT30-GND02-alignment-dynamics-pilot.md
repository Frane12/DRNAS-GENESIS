# FT30-GND02 — dinamika usklađenosti i lokalni obrat
11.12.2026. | nastavak FT30-GND01 (28314ffd7348bdd4e549ba80bee5604f6a341525). Ograničeni numerički pilot, R³ UNKNOWN.

## Izvod
Neka v=G_l*u, tau=G_l*(u⊗u)-v⊗v, m=tr tau>0, U=tau/m, w=curl v, q=|w|>0, xi=w/q, D_v=∂t+v·grad. Definiramo a=xi^T U xi. Egzaktno
D_v a=2(D_v xi)^T U xi+xi^T(D_v U)xi,
D_v xi=(I-xi xi^T)D_v w/q,
D_v U=(D_v tau-U tr(D_v tau))/m.
a je bezdimenzionalan, D_v a ima jedinicu T^-1. Za pozitivni normalizirani filtar U je PSD traga 1. U Galerkinovu polju f=(I-Q)[(u·grad)u], pa D_v w=(grad v)w+νΔw-curl div tau+curl(G_l*f). Beta_v=xi·D_v w/q. To je filtrirana vrtložnost uz putanju v, ne ista veličina kao nefiltrirana materijalna beta iz FT29. Ne poistovjetiti spektralni prijenos s radom kroz rub materijalnog paketa.

## Numerički pilot
FT29 spremljeni tragovi ne sadrže puna polja za ovaj novi tenzor; pretrage repozitorija po checkpoint/snapshot nisu vratile rezultate, što ne dokazuje da starijih arhiva nema. Pokrenut je kratak zasebni pilot: periodična puna nelinearna Fourier-Galerkinova NS, strogi 2/3 rez, RK4, normalizacija ||u0||2=1, Taylor-Green i slučajni seed 20261212, Gaussov toplinski filtar l=.30, 2N padding za kvadratne proizvode, 24 čestice seed 42, slijede v, uzorci 0:.05:1.2, q>=.2. D_v a računa se iz analitičkog lančanog pravila i stvarnog ODE RHS. Budući uzorci koriste se samo za ocjenu. Događaj: barem jedna promjena predznaka beta_v između tri uzorka unutar h=.1; ne tvrdi se da su otkriveni svi kontinuirani obrati. ROC AUC je deskriptivna diskriminacija, ne trenirani ili certificirani prediktor.

| polje | N | nu | dt | prozori | s obratom | AUC(a) | AUC(abs D_v a) | AUC(-abs beta_v) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| TG |24|.02|.01|552|34|.518851|.414263|.929537|
| TG |32|.02|.01|552|34|.518283|.411708|.928969|
| slučajno |24|.08|.01|544|8|.852146|.815998|.855877|

Ukupno 1648 preklapajućih prozora, 76 pozitivnih prozora (ne 76 neovisnih obrata). 1792 valjana uzorka. Slučajno N32 dt=.005 nije završilo unutar raspoloživog vremena, nije uključeno. Nije izoliran utjecaj viskoznosti od početnog polja.
Srednji |D_v a| u pozitivnim/ostalim prozorima: TG24 .065516/.089774, TG32 .065358/.090175, slučajno24 .702289/.133189 (5.27x). Univerzalni porast brzine usklađivanja nije podržan. Blizina beta_v nuli ima viši AUC od oba geometrijska skora u sva tri pokusa. Za TG AUC abs D_v a < .5 ne znači da je geometrija nevažna. Nije testiran dodatni prediktivni učinak uvjetovan beta, niti jedinstvena oštra granica.

## Kontrole
TG24/32: MAE razlike a=.00035952, D_v a=.00184572, beta_v=.00266274; 0/600 različitih predznaka beta_v. Najmanja rezerva prethodne geometrijske ograde na valjanim uzorcima .07598187; nema povrede na promatranim uzorcima. Najveći apsolutni rezidual filtrirane beta bilance s korekcijom odbačenih modova 3.018e-13 (plivajuća aritmetika, identitet unutar konačnog modela). Srednja razlika središnje vremenske diferencije a i analitičkog D_v a: .00030448, .00029600, .00137320. Najveći udjeli repa enstrofije .0173834, .00489165, .00787775. Nema neovisne vremenske konvergencije ni dokaza kontinuuma.
## Reprodukcija i kontrolna točka
Lokalni paket DRNAS_FT30_alignment_pilot.zip, SHA256 41dece3bf2bfba828fcf032b8cb9f5d58ec690d0425d85efd10ef7d8bddc7ad0, ZIP CRC PASS; run.py, 3 NPZ izlaza i results.json. Stupci D: q,a,D_v a,beta_v,rezerva geometrijske ograde,rezidual beta bilance,m,min eig tau. Izvršavanje: OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python run.py 24 .01 tg (zatim 32 .01 tg i 24 .01 random). ZIP isporučen lokalno u razgovoru; binarni prijenos u GitHub nije izvršen. Ovaj zapis ne mijenja postojeće PR-ove, Core runtime ni puni PDF. Nova Core/CI provjera nije pokrenuta u ovom ciklusu. Sljedeće: dovršiti neovisnu prostorno-vremensku kontrolu slučajnog polja, razdvojiti oba člana D_v a, testirati dodanu prediktivnu vrijednost nad beta i D_v beta na novim neovisnim početnim poljima i više l, bez korištenja budućih podataka. Tražiti postojeće pune checkpointove prije dodatnih dugih simulacija.
