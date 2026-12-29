# FIELD-SYS40 · Registar ovisnosti i provjera

**Doseg.** Ovo je integracija navedenih grana na presjeku fd084ba. Za inventar pojedinačnih povijesnih izraza vrijede [registar 2.0](../../v2/formula_ledger.json), [kronologija](../../findings/INDEX.md) i [izvorni graf](../../../../DRNAS_PROOF_DEPENDENCY_GRAPH_2026-12-26.md). Rukopis i tablice ovdje dodaju provjere, uz razliku između ponavljanja iz polja, ponavljanja iz sažetaka i čitanja ranijeg rezultata. Nema tvrdnje o formalnoj reviziji svih povijesnih dokaza.

**Čitanje tablice.** T je torus sa sredinama. R je cijeli prostor s fizičkim integralima. Oba znače glatki solenoidalni neforsirani 3DNS uz $\nu>0$, na kompaktnom prefiksu, u R uz dovoljno opadanje. Oznaka Gk znači periodički Fourierov Galerkinov model. P znači samo početni podatak. U svakom retku je potrošnja zaštićenih $3D_3/4$ **nula**. E označava primjenu jedne kinetičke jednakosti, M primjenu materijalne bilance, S primjenu spektralne bilance. Crta znači da nema zasebnog terećenja. Te oznake ne daju dozvolu za zbrajanje. Brojevi stranica odnose se na [rukopis](sustav.pdf).

~~~mermaid
flowchart TD
  U["u, puna 3DNS, ν > 0"] --> N["G, Poisson, Leray"]
  N --> A["S, ω, Hessian i P"]
  A --> Z["Z i H, LYAP i NS-SAT"]
  U --> X["X čestice, deformacija i metrika 2.x"]
  N --> X
  N --> T["Trijade, prijenos 3.x, kovarijancije"]
  T --> O["Fazni parovi i granica opažljivosti"]
  Z --> O
  A --> G["Gramova projekcija i reakcija P4"]
  Z --> R["M, pragovi i prvi dosezi"]
  N --> D["Duhamel i JF3–4"]
  N --> F["Materijalni G, JF1–2"]
  R --> F
  F --> J["R1–5, rubovi i R8"]
  R --> B["Sat, a i cijena pomaka"]
  D --> H["R6–7, novi kvadrat"]
  D --> Q["Srednji pojasevi s konačnom memorijom"]
  T --> Q
  B --> L["Pohrana i ograničeni množitelj"]
  L --> C["Uvjetni nastavak"]
  Q --> C
  R --> V["Mapa presjeka i divergentna cijena"]
  V --> C
  N -. "provjera strukture" .-> TAO["Tao, izdvojena kontrola"]
~~~

## Stanje, spektri i geometrija

| ID i izvor | Definicija, domena i ovisnost | Fizika i način provjere | Ograničenje, kontratest i sljedeći korak | Račun |
|---|---|---|---|---|
| 01 [Osnova](../../../ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment10/extreme_regeneration/doubling_cut/CORE.md) | T,R. $U=2E$, $Z=\|\nabla u\|^2$, $A_2=\|Lu\|^2$, $P=\langle Lu,N\rangle$. | Str. 2, projekcija i energija. Egzaktno $Z'=2(P-\nu A_2)$. Kontrole u svih 24 novih prolaza. | Energija kontrolira površinu ispod Z. Par 03a pokazuje oba smjera na ravnoteži. Treba ograničiti vrh. | E |
| 02 [LYAP02](../../../lyap02/README.md) | T,P. $Z_o=Z/2$, palinstrofija $A_2/2$. Iz 01. | Ista kvadratna opažanja, suprotno rastezanje. Ponovljene simboličke provjere 28 monoma u obje obitelji. | Početni pad ispravljenog funkcionala nije kontrola cijelog prefiksa. | — |
| 03a [Prilog](../DRNAS_Fluid_kao_sustav.pdf) i [novi par](results/exact.json) | T,P. Iz 01, racionalni konjugirani modovi. | Str. 3 i 9. Dva rastava i FFT s Hessianom u fizičkom prostoru. Razlike 7 i −18. | Zajedničke korelacije do reda tri i spektar tlaka ne daju prognozu novog para. Testirati zatvorenost ako se dodaju četvrte korelacije. | — |
| 03b [Optimal Recharge](../../../ns_sat_optimal_recharge/dynamic-analysis/README.md) | T,R. $c=Lu-Zu/U$, $\delta=\|N-2\nu c\|^2/\|N\|^2$ za $N\ne0$. Iz 01. | Kvadrat dovršen u $H=P-\nu A_2$. Ponovljena 32 racionalna polja i MAC mjerenja. | Mali relativni gubitak nije nužno rast neto snage. Degeneracija $c=0$ zahtijeva zaseban slučaj. | — |
| 04 [Kvadratna reakcija](../../../ns_sat_optimal_recharge/QUADRATIC-BRAKE.md) | T,R. $Q=UH/(\nu Z^2)$, $J_\pm=\int H_\pm^2/Z^3$. $Z>0$. Iz 01. | $\phi=H_+/(2Z^2)$ daje $\phi'+2J_+'=1_{H>0}H'/(2Z^2)$. Ponovljen panel 16 parova i cijeli dokaz konačnih presuda. | Povećanje $Q,Q',Q''$ u pojedinom polju ne utvrđuje trajnost. Potrebna kumulativna ograda. | E |
| 05 [FIELD 2.0](../../v2/DRNAS_Teorija_polja_fluida_2_0.tex) | T,R. $\dot F_X=AF_X$, $g_X=F_X^TF_X$, $\det F_X=1$. Iz 01. | Str. 9. Oduzimanje $A^2$ u drugom izvodu deformacije. Normalizacija $Z_o=Z/2$, $H$ ondje Hessian, $Q=A_2$. | Materijalna crta i vrtložnost razilaze se difuzijom. Metrika sama ne daje tlak. | — |
| 06 [2.6–2.7](../../DOPUNA_2_7_REGISTAR.md) | R,P. FT27-01, disjunktni kompaktni izvori, $Z_o$. Iz 05. | Hessian udaljenog izvora ulazi u drugu derivaciju razlike enstrofija. Analitička usporedba s kontrakcijom str. 9. | Nulta početna izravna sprega ne znači nezavisnost. Za kasnija vremena trebaju miješani članovi. | — |
| 07 [2.8](../../findings/FT28-AUDIT01.md) i [2.9](../../findings/EXIT-PRODUCT03.md) | T za tangentni pilot, R za $W=UZ$. Iz 01. | Novi zaključani preokreti i diferenciranje $W$, str. 4 i 13. | MIX promašaj. Za izlaz iz velikog režima treba doseći mali produkt na provjerenom rezu. | E |
| 08 [3.0](../../findings/FIELD-3-0.md), [prijenos](../../findings/FIELD-TRANSFER01.md) | T. $H_K$ neto snaga pojasa, potpuna ortogonalna razdioba. Iz 01. | Str. 9. Antisimetrija $T_{ijm}$. U faznim parovima ista snaga za svaku početnu težinu. | Povratak pozitivnog predznaka ne vraća iznos. Treba zadržati faze i prethodni manjak. | — |
| 09 [Kasni rekordi](../../../spectral-records/README.md) | R. Za svaki kasni indeks biraju se podaci. Iz 08. | Raniji primjer velikog prijenosa oko K. Usporedba kvantifikatora s jednom putanjom na str. 7–8. | Nije beskonačan niz za jedne podatke. Potrebna uniformna cijena za istu povijest. | — |
| 10 [Kovarijancija](../../findings/STRESS-COV01.md), [memorija](../../findings/STRESS-MEMORY02.md) | R. $R_u=\int u\otimes u$, $a_n=n^TR_un$. Iz 01,08. | Cauchy daje $\lvert\widehat N(\rho n)\rvert^2\le(2\pi)^{-3}\rho^2a_n(U-a_n)$. Isti $R_u$ novog para na T. | Iznos iz kovarijancije ne određuje fazu vremenskog integrala. Treba kontrola iz str. 8. | — |
| 11 [Gram](../../../../DRNAS_COMMON_GRAM_NUMERATOR_2026-12-26.md), [reakcija](../../../../DRNAS_RELATIVE_ORTHOGONAL_RESPONSE_DYNAMICS_2026-12-26.md) | T,R. $G_*=UA_2-Z^2>0$. Iz 01,05. | Str. 9. $\Gamma_{\rm P4}=2G_*J_o$. Provjereni arhivski skalari na oba kraja N384, pola koraka i N448. | P4 hrani, ekstremni kraj djelomično koči. Izbjegavati dijeljenje sa 0 i prijenos predznaka. | — |
| 12 [Vrtložnost i tlak](../../../ns_sat_optimal_recharge/dynamic_reciprocal/tg_causal_verification/archive_signed_sources.md) | T,R. $K=\nabla^2p$, $\omega=\nabla\times u$. Iz 05. | Str. 9 i [FFT](results/verification.json). Viskozna dva člana uključena. | Hessian daje oba predznaka. Za granični rast kontrolirati trajanje i poravnanje. | — |
| 13 [Korekcija helicitetom](https://github.com/Frane12/DRNAS-GENESIS/issues/291#issuecomment-7783788099) | T,R. Prostorno konstantan $\lambda$, solenoidalno polje. Iz 12. | Str. 9. Dvije mješovite kontrakcije nula po dijelovima. Analitička provjera. | Oduzimanje $\lambda u$ ne mijenja unutarnje rastezanje. Ostaju interakcije između pojaseva. | — |

## Povijest, pomični pragovi i otvoreni uvjeti

U sljedećoj tablici D je [izvorni direktorij doubling_cut](../../../ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment10/extreme_regeneration/doubling_cut), a R1–R8 se odnose na [RECHARGE](../../../ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment10/extreme_regeneration/doubling_cut/jerk/RECHARGE.md).

| ID i izvor | Definicija, pretpostavke i ovisnost | Fizika i provjera | Ograničenje i preostali korak | Račun |
|---|---|---|---|---|
| 14 [Duhamel](../../findings/RECHARGE-ANGLE08.md) | T,R. $H_s=e^{-\nu sL}$. Iz 01,08. | Staro toplinsko polje plus integral novog. Str. 8 i [7 pojaseva](results/dyadic.json). | Križni član −318.269. Monotona zamjena apsolutnim vrijednostima gubi kompenzaciju. | — |
| 15 D/CORE §1 | T,R. $g=\lvert G\rvert$, $F,\bar F$ i $l_F$ na str. 10. Iz 05,12. | $R_G$ iz produktne derivacije ili divergencije tenzora. Radijalna i kutna disipacija $d_F=D_{r,F}+D_{a,F}/4$. | Izostavljanje $F'$ kvari račun i u padu. Kutna gustoća samo gdje je $g>0$. | M |
| 16 D/CORE (1) | T,R. $R_{\rm rem}=\mathscr K-m$, $w=(1+\ell)^{-1}$. Iz 15. | $\Gamma$ ima isti rad izravno, s pomičnim pragom ili kroz pohranu. Plaćeni dio ograničava $\|G\|_{3/2}\lesssim Z$ u R. | Nepotpuni pad zahtijeva jedan rub. Puni iznos nije samo razlika pohrane. | M,E |
| 17 [Tlačni ostatak](../../../ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment10/FRESH_PRESSURE_DUHAMEL_COMMON_OBJECT_AND_MEMORY.md) | T,R. $R^\sharp$ iz praga brzine, str. 15. Iz 01,12. | Oduzeta memorija praga. Na nativnoj mreži ostaje potpisana Galerkinova korekcija. | Ne poistovjetiti s ostatkom akceleracije ili sektorskim $R_N$. Potrebna kontrola novih tenzora. | — |
| 18 D/JERK_FEEDBACK, JF1–2 i R1–2 | T,R. $v=u_t$, $J=u_{tt}$, $A_F'$. Iz 15,16. | Str. 10. Trzaj, konvekcija, vremenski kvadrat, oba pomaka i rub. Ponovljeno 60 prefiksa i 23 kontrole. | Završni JF2 defekt .015655. Kvadrat sam nije raspoloživ za drugo plaćanje. | M |
| 19 R3–4 | R. Hipotetska grana, konačan horizont, $X\to\infty$. Iz 14,18. | Razlika dvaju susjednih toplinskih integrala. Arhivski izvod daje $\mathcal Q/(\nu^2X)\to\infty$ i ostatak reda $\sqrt X$ za povrat minus kvadrat. | Nije red za puni $\Gamma$. Numerika na jednoj etapi ne testira limes. | M,E |
| 20 R5 | T,R. $F'$ lokalno BV. Iz 18. | Zajednički Hessian, Stieltjesov atom i trag. [Ponovljena kontrola](results/return_ledger.json). | Bez atoma sintetički test mijenja iznos za .273316. Zadržati sve povratke u kronološkom redu. | M |
| 21 D/INCREMENTS, JF3–4 i R6–7 | R, Gk uz vlastiti N. Iz 14. | $Y'=B$, $B'=C$. Rub $tQ(0,t)$, Gram i povrat daju stari križni i novi kvadrat, str. 11. Ponovljen toplinski obračun N320. | U R integrabilnost starog dijela ne kontrolira novi. Različita težina od str. 8. | — |
| 22 [record_price](../../../ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment10/extreme_regeneration/record_price/README.md) | R, singularna hipoteza, analitička kompaktnost nakon translacije. Iz 15. | Za prag $H=bX^{3/2}(1+\ell)\sqrt{U_0/U}$ raniji rezultat zahtijeva $(I_r+I_a)/\ell\to\infty$ na rastućim rekordima. | Ovo je neponderirana cijena. Za $w$ i stvarni F treba zaseban prijenos. | M |
| 23 [extreme_regeneration](../../../ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment10/extreme_regeneration/README.md), D/REPETITION i SWITCHES | R. Kasni brzi kontakti, fiksni K, $B_j\le K$. Iz 14,22. | D/CORE (4) daje $\Gamma/\nu^2\ge c_KN_K-C_K$. Lokalni pad optimirane korelacije barem $c_Kh^2$ u (27) za gustoću prirasta. | Mali pomak ne isključuje kasniju obnovu. Brojanje brzih etapa ne uključuje sve spore etape. | M |
| 24 R8 | R, svaki rez istog rješenja. Iz 16,18–20. | Granica na pozitivni zbroj str. 10 ekvivalentna je traženoj gornjoj ogradi do podatkovne konstante. | Otvoreno i pri samim rekordima. Ne prenositi izraz reda $\sqrt X$ u log-log. | M |
| 25 [Tao](../../../ns_sat_optimal_recharge/tao_structural/README.md) | R za strukturnu razliku, periodički konačni uzorci za provjeru. Iz 01,17. | Parnost fizičkog operatora i točno poništenje 5 skupina. Ponovljeni integrali N64/N80 iz arhive. | $\langle u,F\rangle=0$ ne daje $\langle Lu,F\rangle=0$. Neuspjeh doslovne tablice i [nastavka](../../../ns_sat_optimal_recharge/tao_structural/FROZEN_CONTINUATION_GATE_FAIL.md) ostaju. Nijedan novi NS korak ne koristi F. | — |
| 26 [Promjena skale](sustav.tex) | R, $Z_0>0$. Iz 01. | Str. 4. Dvije derivacije energije, dvije konstrukcije sata, točkaste provjere u kodu. | T mijenja kutiju. Sam $r\le1$ nema informaciju o konačnosti vremena. | E |
| 27 [Pohrana i cijena](results/nhc.json) | R,T. Iz 01,26. Aktivni rekord za mjeru $\mu$. | Str. 5–6. Eliminacija četvrtog reda, konveksna minoranta, neovisna NHC provjera polinoma. | Globalna konveksnost oborena. Ostaje gornja ograda potpisanog ublaženog rada i pomaka. | S |
| 28 [Operator](transition.py) | R analitički, Gk za podatke. Iz 14,26,27. | Str. 7. Za svaki prvi doseg prijenos profila i povijesti. Prijelazi teleskopiraju. Cijena svake etape mjeri se jednom. | Jedan prihvaćen doseg. TG ne prolazi mrežnu provjeru. Spore etape, padovi, zadnji rez i komplement podskupa ostaju u procjeni. | E,S |
| 29 [Novi pojasevi](donors.py) | R uz potvrđene hipoteze [Seregin 1.1](https://arxiv.org/abs/1104.3615). Iz 14,26–28. | Str. 8. Raniji dijelovi uniformno kvadratno sumabilni. Dvostruka kvadratura i krajevi N320/N352. | Ograničenost novih dijelova na podnizu otvorena. U Gk nisu testirana kasna pomična sidra. | E |

**Kontrola dvostrukog brojanja.** Zamjene $U'= -2\nu Z$, energije u satu $\sigma$ i cijene $e_j$ zatvaraju isti redak. Izravni $\Gamma$, pohrana s memorijom, JF2 i R5 trebaju se slagati na svakom rezu. Toplinski Gram i R6 su dva zapisa iste promjene. Uklanjanje $\int\mathcal J_4$ vraća upravo $\int a_M\,d\ell$ i krajeve. To nije bonus za R8. Kod uspoređuje te zapise odvojeno.
