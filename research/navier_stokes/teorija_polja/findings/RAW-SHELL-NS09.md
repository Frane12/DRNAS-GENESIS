# RAW-SHELL-NS09 — prostorna projekcija izvora tijekom stvarnog prolaza

14.12.2026. | EGZAKTNO: konačnomrežna Hilbertova dekompozicija. DNS test registriran, status provjeriti u CI-u. Izvori [NS08](RAW-SHELL-NS08.md), [NS07](RAW-SHELL-NS07.md), [NS04](RAW-SHELL-NS04.md), [DOUBLE-LEDGER01](DOUBLE-LEDGER01.md). Main 7b01d58a332b196f71441be06250d72e4563d66e.

## Dodatni rastav istog troška

U oznakama NS08 neka Fourierov konačnomrežni realni Hilbertov produkt sadrži rFFT multiplicitete. Po modu i (vektorski kompleksni koeficijenti tretirani kao realni Hilbertov prostor) neka d_i=||v_i||², j_i=2 Re<v_i,f_i>, s_i=||f_i||². Grupiraj modove u ljuske x=|k|²; d_x,j_x,s_x su zbrojevi po grupi. Stavi c(d,j)=j²/(4d) za d>0, 0 za d=0 (tada j=0). Točkasto:

    s = c(d,j)
        + [sum_x c(d_x,j_x)-c(d,j)]
        + [sum_i c(d_i,j_i)-sum_x c(d_x,j_x)]
        + [s-sum_i c(d_i,j_i)].

Svaka uglata zagrada je nenegativna. Prve dvije slijede iz ponderiranog Cauchyja ili varijance koeficijenata j_i/(2d_i) između grupa i unutar njih. Zadnja je ortogonalni rezidual projekcije f_i na realni pravac v_i; na d_i=0 cijeli s_i ostaje u rezidualu. Zbroj svih triju jest prostorna neučinkovitost NS08. Integracijom se uz vremensku varijancu dobivaju četiri nenegativna dodatka iznad J²/(4D). Svi su bezdimenzijski nakon integriranja. Ne tvrdi se da su to neovisne fizičke sile ili toplinska energija; unutarmodalni rezidual može uključivati kompleksnu fazu i polarizaciju. Prikaz po ljuskama je ovisan o spektralnom grupiranju. Za R³ zahtijeva odgovarajuću disintegraciju kontinuumskog Fourierova prostora; ovaj zapis numerički koristi samo T³.

## Ciljani worker, bez nepotrebnog ponavljanja

NS04 stress04.json i NS08 arhive čuvaju skalare, ne puni F ili polja kritičnog prolaza. Stoga je za stvarni S i prostorni rezidual potreban novi dijagnostički prefiks. Isti NS04 seed overlap, ν=.003, K=8, tri uparene konfiguracije (96,.01),(96,.005),(128,.01), stani na t=.52 umjesto .8. Upotrijebi isti NS01 Grid i NS03 seed, isti RK4; b=P_{≥Q}u s NS04 rezom, bez UV reza radi izravne usporedbe s NS08. Preuzmi samo odgovarajući stari ZIP, potvrdi SHA256/CRC, provjeri P, d, j, l, e i energiju na svim izračunatim dijagnostičkim čvorovima prije usporedbe integrala. Na .40,.45,.50 spremi normalizirane Fourierove koeficijente (kompleks128) za kasniji replay. Očitati pune stopе od .35 do .52, integrirati na starom interpoliranom prolazu (koji se mora reproducirati). Provjeriti nenegativnost rastava, zatvaranje ukupnog troška, identitet s NS07 i vremensku varijancu; zadržati razlike dt i N odvojeno. Uspjeh je reprodukcija i stvarno izmjeren S, ne dokaz univerzalnog gašenja. Izlaz, hash i log provjeriti u sljedećem ciklusu. Native SAT/MATH/NHC NOT_RUN; R³ OPEN. Nema tvrdnje o novom provedenom DNS prije CI potvrde.


## Završni CI audit
[Run 49388074122](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49388074122) 3/3 SUCCESS; source 9e7d078d3c0090ee8dfcaed444c938a754591a64. [Log-derived audit](../evidence/RAW-SHELL-NS09/log_review09.json), original NS04 scalar SHA256 and CRC checked by CI. Output artifacts 16807637549, 16806649988, 16806119076 are available; reported digests recorded, output bytes not independently rehashed here. The registered worker writes Fourier checkpoints at .40,.45,.50 and CI upload completed. No new integration in this audit.

| N | dt | S | minimal | temporal | radial | within shell | modal residual |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 96 | 0.01 | 1.224147861 | 0.163153091 | 0.006683463 | 1.045730392 | 0.004177173 | 0.004403743 |
| 96 | 0.005 | 1.223895808 | 0.163292494 | 0.006568259 | 1.045544022 | 0.003985586 | 0.004505447 |
| 128 | 0.01 | 1.227963805 | 0.160494047 | 0.007095520 | 1.052699879 | 0.003423903 | 0.004250457 |

At N128, radial 85.7273%, total spatial residual 86.3522%, minimal 13.0699%, temporal (including reported endpoint interpolation excess) .5778%, within-shell .2788%, modal .3461%. The actual S is 7.65115 times the integrated Hilbert minimum. S is a normalized force norm squared integrated over time, not physical kinetic energy, not extra dissipated heat, not a proof of universal decoherence. Paired dt refinement changes S -0.02059%; same-dt spatial refinement changes S +0.31172%. Max decomposition defect 2.220446049250313e-16, identity 5.773159728050814e-15, old scalar replay 6.661338147750939e-16; max sampled crossing balance error 0.000033466783286098534. No rigorous continuum convergence or uniform R3 bound, no blind holdout. The large radial projection term is a diagnostic of this input only. Next prioritize signed shellwise coefficient dispersion and its origin in the actual nonlinear operator using stored checkpoints; avoid re-integrating this prefix. Include a distinct low-mode control if needed. No new PDF or proof admission.
