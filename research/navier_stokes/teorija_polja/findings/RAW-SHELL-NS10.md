# RAW-SHELL-NS10 — potpisani radijalni koeficijenti i stvarno napajanje omjera

14.12.2026. | EGZAKTNO: radijalna Hilbertova projekcija i potpisani rastav. NUMERIČKI: NS09 potvrđen, novi replay registriran. R³ OPEN. Izvori [NS09](RAW-SHELL-NS09.md), [NS08](RAW-SHELL-NS08.md), [NS07](RAW-SHELL-NS07.md), [NS04](RAW-SHELL-NS04.md). Integracijski HEAD 3432fd94926155c8929c6c2a71c5d4e5dfd3361a. Nije bibliografska tvrdnja o novosti.

## 1. Radijalni koeficijent iz pune nelinearnosti

Zadržimo trenutni G,M,q,m=(x-qK²)G≥0 i b=P_{≥Q}u iz NS04/09. Za stvarno polje b, N(b)=-Π div(b⊗b). Na periodičkoj ljusci x=|k|² neka U_x=Σ|b̂|², T_x=Σ Re(b̂*·N̂(b)), uključujući Fourierove multiplicitete. D_x=νm(x)U_x/M, J_x=G(x)T_x/M. Ako D_x>0, točno

    α_x=J_x/(2D_x)=T_x/[2ν(x-qK²)U_x].

Na D_x=0 imamo J_x=0, α_x=0 po konvenciji. Ne dijeliti nulom niti pretvarati malen nazivnik u certificiran fizikalni maksimum. Dimenzije α_x su 1, D_x,J_x su 1/t. ΣT_x=0 za solenoidalni b i puni projektirani operator, no ΣJ_x nije nula. Na R³ analogni argument s konačnim radijalnim particijama vrijedi bez pojedinačnih Fourierovih modova; kontinuumska uniformna procjena nije izvedena.

J_x>0 može biti G>0,T_x>0 (dotok prema pozitivno ponderiranom repu) ili G<0,T_x<0 (pražnjenje negativno ponderiranog donora). Ne poistovjetiti rast omjera s rastom fizičke energije repa. Suprotne kombinacije smanjuju omjer. G je adaptivni množitelj iz deriviranja P, nije nova sila. Ove kategorije nisu individualne trijade ni tvrdnja o smjeru fizičkog toka između baš dviju ljusaka.

## 2. Zadržavanje predznaka u kvadratu

Uz D=ΣD_x, J=ΣJ_x i c(d,j)=j²/(4d) za d>0, inače 0, uvedi

    C_+=Σ_{J_x>0} c(D_x,J_x),
    C_-=Σ_{J_x<0} c(D_x,J_x).

C_++C_- je radijalno projicirani trošak NS09. Potpisana bilanca daje egzaktno

    P'=e+C_+ − Σ_{J_x>0} D_x(1−α_x)²
             − Σ_{J_x≤0}(D_x−J_x) − l.

Ovdje e=(J_G−J_b)/M, l=νR_out/M+D0 u općoj prstenastoj varijanti; za puni b iz NS04/09 R_out=0, l=D0. Svi oduzeti članovi nenegativni. Pozitivni i negativni rad nisu isti izvor: C_- ne smije biti interpretiran kao korisno napajanje. Negativna radijalna stopa ostaje stvarna korekcija, a ne kvadratna cijena koju bi nužno trebalo dodati fizičkoj energiji. Posebno je dovoljna, ali zasad otvorena, uniformna ograda odgovarajućeg integralnog C_+ uz oduzete gubitke i e→0 iz NS04. Ovdje nije dobivena univerzalna gornja ograda.

## 3. Koliko radijalne varijance dolazi od suprotnih kanala?

Za bilo koju disjunktnu particiju ljusaka g, D_g=Σ_g D_x, J_g=Σ_g J_x. Vrijedi

    V_rad=Σ_x c(D_x,J_x)−c(D,J)
         =[Σ_g c(D_g,J_g)−c(D,J)]
          +[Σ_x c(D_x,J_x)−Σ_g c(D_g,J_g)].

Oba člana nenegativna. Koristimo particiju prema predznaku G i J_x; numerički nerazlučene male J_x ostaju zasebna skupina uz unaprijed fiksiran prag 1e−12 max(1,Σ|J_x|). Particija se bilježi, a egzaktni potpisani kvadrat koristi stvarne J_x bez praga. Time se razlikuju suprotni kanali od disperzije intenziteta unutar istog kanala. Nema pretpostavke da su kanali jednaki ili da negativni rad dominira. Lokalno 12.000 egzaktnih Fraction regresija potpisanog kvadrata, particije i rubnog D=0 (3000 panela, 12 ljusaka); isti izvod nije neovisna stručna recenzija.

## 4. Replay bez nove DNS

NS09 već integriran i potvrđen. Na N128 stvarni S=1.227963805, radijalna varijanca 85.7273% S, minimum 13.0699%; ne zaključivati da je 85.7% fizičke energije disipirano. NS10 čita tri originalna NS09 ZIP-a, provjerava SHA256 i CRC i devet punih stanja (.40,.45,.50), N96 dt=.01/.005 i N128 dt=.01, ν=.003, K=8. Ponovno izračunati puni N(b) i njegov rad po ljusci; usporediti P,D,J,S,radijalni trošak s NS09 izvornim dijagnostičkim čvorovima. Izmjeriti C_+,C_-, grupne varijance, potpisani neto rad i doprinos svake ljuske. Očuvati puna polja i ne integrirati putanju ponovno. Na .50 je uzorak nakon prvog dosega .2, ne sastavni dio cijelog prvog prolaza. Tri vremena nisu vremenski integral NS09; ne izmišljati integrirani udio. Usporedba dt i N odvojeno. Uspjeh = identitetska reprodukcija i stvarni doprinosi, ne dokaz univerzalnog gašenja. Native SAT/MATH/NHC NOT_RUN; GLOBAL_R3 OPEN.


## Završni CI audit
[NS10 run 49389399338](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49389399338), job 152009150810 SUCCESS. Output ZIP 16807142915, 1303140 bytes, SHA256 974c8d8084b61a7dcf13e89d835c0802c9a1490c94f8e21d1088edbb90efc835, CRC PASS independently confirmed; signed10.json SHA256 01b8bcf0e713a16add93832637f3a610e1328810c68850a51f5114a30a8cab84. 12000 exact checks, 9 stored states, max identity 5.329070518200751e-15, relative α identity 6.034751429271137e-15. N128 t=.45 receiver feed net +.9040904, donor depletion +.9088709, receiver depletion −.0057922, donor feed −.6883982 (normalized rates, not energy); t=.50 lies after first .2 crossing. Dominant radial projection terms do not imply universal loss. [SHELL-CONSERVATION01](SHELL-CONSERVATION01.md) gives an exact periodic countercontrol with zero instantaneous radial variance and positive P' inside the active band. No universal closure.
