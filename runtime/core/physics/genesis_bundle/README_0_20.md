# DRNAS GENESIS 0.20 — Backreaction Engine

Kumulativna nadogradnja 0.19. U `DRNAS_GENESIS_0_13` nova ruta `backreaction`.

## Reprodukcija
Python 3, NumPy, SciPy, SymPy. `python benchmark_backreaction.py`, `python backreaction_symbolic.py`, `python run_all.py backreaction example_backreaction.json`, `python run_all.py backreaction example_backreaction.json --audit certificate_backreaction.json`, `python benchmark_causal4.py`.

## Model i pretpostavke
Poznata skalarno-tenzorska obitelj: S=integral sqrt(-g_E)[R_E/2-(grad phi)^2/2]+S_dust[A(phi)^2 g_E,psi], A=exp(beta phi+kappa phi²/2). Potpis (-+++), 8*pi*G_E=c=1. Ravni FLRW, bez potencijala, pozitivna prašina. H_E(0)=-1, a_E=1, phi=phidot=0, rho_E=3. F=A^-2 je Jordanov koeficijent gravitacijske akcije. N=-ln a_E. EOM: 3H_E²=rho_E+phidot²/2; Hdot_E=-(rho_E+phidot²)/2; phiddot+3H_E phidot=-alpha rho_E; rhodot_E+3H_E rho_E=alpha phidot rho_E; alpha=d ln A/d phi. Uz x=phidot/(sqrt(6) H_E)=tanh w: phi_N=-sqrt(6)x, w_N=3x/2+sqrt(3/2)alpha, (ln(-H_E))_N=3(1+x²)/2. Jordan: a_J=A a_E, dt_J=A dt_E, H_J=(H_E+alpha phidot)/A, rho_J=rho_E/A^4. Prašina: rho_J a_J^3=3. K_J=12[(dH_J/dt_J+H_J²)²+H_J^4]. K_J/F² je dijagnostika zakrivljenosti u lokalnoj gravitacijskoj skali, ne potpuna frame-invariantna opservabla.

## Dokaz ograničenja (unutar ove obitelji)
Hdot_E=-(3/2)H_E²-phidot²/4 <= -(3/2)H_E². Početna kontrakcija ne može prijeći u širenje u Einsteinovoj metrici, a ako se rješenje nastavlja do N->infinity, t_E<=2/3 i K_E>=12 exp(6N). Ako zahtijevamo da a_J>=a_min>0 do N->infinity, tada A=a_J exp(N)>=a_min exp(N) i F<=exp(-2N)/a_min² ->0. Zato za tu asimptotiku ne možemo istodobno održati pozitivnu donju granicu F i nenulti minimalni a_J. To nije univerzalni no-go za druge akcije niti dokaz da je svaka Jordanova geometrija singularna. F->0 je dijagnostika degeneracije efektivnog gravitacijskog koeficijenta, ne dokaz nestabilnosti perturbacija.

## Rezultati
24 kandidata (beta 0,0.001,0.01,0.1; kappa 0,0.01,0.1,0.3,1,3). Svi integrirani do N=12 i ponovljeni Radau metodom; 12 barem jedan uzorkovan prijelaz H_J iz negativnog u pozitivno, 7 s H_J>0 na kraju. Moguće je propustiti prijelaze između uzoraka. Najveći logaritamski ostatak dust conservation 8.444e-10. 4/4 simboličke kontrole; 1 kontrola krivotvorenog rezultata i jedna kontrola udvostručene rezolucije. Prvi audit prijelaza imao je numerički problem pri H_J≈0: korijen se sada računa iz bezdimenzijskog faktora, H_J=0 zapisuje se na korijenu. Prvi pokušaj negativne kontrole otkrio je preveliku apsolutnu toleranciju za mali F; uvedena je relativna provjera za pozitivne veličine. Nakon korekcija ponovljen cijeli panel. Auditor koristi istu jednadžbu i drugi integrator, ne neovisan dokaz. Stari causal4 benchmark ponovno prošao 72+72 zadatka i 72 negativna certifikata.

## Granice
Ovo je novi lokalni dinamički modul, ne samodosljedna kvantna nelokalna gravitacija. Polje reagira na trag materije i ima povijest određenu početnim uvjetima; nema izračuna zakrivljenog Greenova operatora zajedno s evolucijom metrike. Nema sferične granice, horizonta, anizotropije, kvantnih korelacija, perturbacijske analize ili opservacijskog fitanja. Kanonski kinetički član pozitivan, ali ne dokazuje globalnu stabilnost. Izbor akcije, parametara i testova zadao asistent; nije autonomna sinteza. Nije integrirano s native CORE ni GitHubom. Literatura o ekvivalentnim okvirima: Rondeau i Li, Phys. Rev. D 96 124009 (2017), doi:10.1103/PhysRevD.96.124009; Catena, Pietroni i Scarabello, Phys. Rev. D 76 084039 (2007), doi:10.1103/PhysRevD.76.084039.
