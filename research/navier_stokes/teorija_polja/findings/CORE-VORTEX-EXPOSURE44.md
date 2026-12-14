# CORE VORTEX-EXPOSURE44 — lokalna geometrija i globalna koncentracija
14.12.2026. | RESEARCH_ONLY | R³ OPEN | novi CI rezultati još nisu prihvaćeni.
Nastavak [orchestratora #93](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49239499091), [RAW-FIELD-PERTURB43](RAW-FIELD-PERTURB43.md) i [UNIFIED38](RAW-UNIFIED-RELATIONS38.md). Ne mijenja solver, dokaznu memoriju, postojeći raspored niti HOLDOUT.

## Polazni nalaz #93
T3-VORTEX-EXPOSURE40 je izvršio 400 racionalnih lokalnih kontrola, pet native odluka i četiri periodičke konfiguracije na 32³/48³/48³-fine/64³. Vremenski gate PASS, prostorni gate FAIL (7,405%), rep FAIL, bilanca PASS. Na 64³ maksimalne kroz vrijeme prostorne sredine pozitivnih potencijala: raw 1.4148241612864925, angular .9691192088845737, full .8509508122383439. Smanjenje omjera tih maksimuma 39,85%, nije postotak ukupne disipirane energije niti uniformni kontinuirani bound. Maksimumi ne moraju nastupiti u istom trenutku. Izvještaj UNKNOWN_REFINEMENT_REQUIRED.

## Egzaktan most
Za glatki neforsirani nestlačivi tok, prostorni prosjek na T³ (integral na R³ uz dovoljan pad), E=||u||²/2>0, q=|ω|², Z=<q>/2, ρ=Z/E, S=sym∇u, p_s=ωᵀSω, d=|∇ω|², P=<p_s>, J=<d>=||Δu||².
E'=-2νZ. Lokalno (∂t+u·∇−νΔ)q=2p_s−2νd.
Na q>0, ω=aξ, |ξ|=1, d=|∇a|²+a²|∇ξ|²; na q=0 koristi se cijeli d, ne dijeli se s q. Definiraj c=q/(2E). Tada:
(∂t+u·∇−νΔ)c=(p_s−νd+νρq)/E.
Na a>0, ovo je 2c(ξᵀSξ+νρ)−ν(|∇a|²+a²|∇ξ|²)/E.
S_c=p_s−νd+νρq; <c>=ρ. Integriranjem F=<S_c>=P−νJ+2νZ²/E=P−Dρ=Eρ', Dρ=ν||(A−ρI)u||².
F_loc,+ = <(S_c)_+>, F_loc,- = <(−S_c)_+>. Egzaktno F=F_loc,+−F_loc,-; (F)_+≤F_loc,+. Ne zamijeniti pozitivne dijelove integrala i lokalne veličine.
Za q>0, V_full=2(p_s−νd)_+/q, V_shift=2(S_c)_+/q. Vrijedi V_shift≤V_full+2νρ; na q=0 S_c=−νd≤0. Stoga F_loc,+≤<(p_s−νd)_+>+2νρZ. Time se povezuju lokalni potpisani izvori, geometrijsko slabljenje i spektralni prag. Ekspozicija koja je ponderirana q bitna je za F; neponderirane prostorne sredine V same nisu ograde za F.
Kumulativno ρ(t)−ρ(0)=∫F_loc,+/E−∫F_loc,-/E. Ograda samo pozitivnog dijela daje dovoljnu kontrolu ρ na promatranom glatkom intervalu; nije globalna regularnost. Potrebna kontrola kritične norme i puni kontinuirani PDE most. Galerkin lokalna točkasta PDE sadrži rezidual, ali prostorno integrirana bilanca vrijedi zbog ortogonalnosti spektralnog reza. Ne tvrdi se lokalna PDE točnost iz uzoraka.

## Predeklarirano profinjenje
Isti CLOSURE29 početni podatak (E0=1.70375, Z0=4.76625), ν=.01, T=3, ista RK4/CFL politika i 97 uzoraka. Pin parent blob 693b5d4440ccbff56c81f6344dd3d8672a8e714a i EXPOSURE40 blob 914a334a1726c7a803c913dbe18aa1f753a79611. N96 refine1/refine2, N128 refine1; 32³ kratki smoke. Odvojiti prostornu i vremensku usporedbu. Ponoviti stare 5% space, 2% time, 5% rep, bilance 1e-5/1e-4; novi potpisani tragovi (ρ,F,Dρ,F_loc,+/-,Dmag,Ddir,ponderirano full) uspoređuju se po cijelom zajedničkom uzorkovanju, max pogreška podijeljena max apsolutnom vrijednošću finije putanje (floor 1e-8), iste 5%/2% granice. Trapezna kvadratura ρ nije intervalna ograda, bilježi se defekt. Racionalna provjera na prethodnom katalogu i kratki smoke prije skupljih poslova. Native SAT odluke iz #93 ostaju prethodni rezultat, ne izvode se nove native odluke ovom kampanjom.

[Izvršivi kod](../../../challenges/ns_sat_vortex_exposure44.py) · [Workflow](../../../../.github/workflows/core-vortex-exposure44.yml). Rezultati se objavljuju kao GitHub Actions artefakti. Ne proglasiti prolaz ako je samo status izvođenja SUCCESS; usporediti sva vrata i sirove tragove. Globalna regularnost UNKNOWN.
