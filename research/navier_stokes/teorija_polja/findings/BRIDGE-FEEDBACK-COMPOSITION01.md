# BRIDGE-FEEDBACK-COMPOSITION01 — donorska bilanca, potpisana rezerva i kritični integral svih skala
13.12.2026. Kompozicija RAW-FEEDBACK40/41, RAW-SCHUR35, CORE-COMPOSITE47–52 i BRIDGE04. Egzaktni identiteti uz glatki neforsirani nestlačivi 3D NS s potrebnim raspadom/integrabilnošću na R³; zasebni audit periodičkih CI sažetaka. Opća R³ regularnost OPEN. Bez tvrdnje o bibliografskoj novosti.

## 1. Isti funkcional, isti rezovi
N=−P_Leray div(u⊗u), ν>0. K>0, Q=K/4, H=18K/5, ρ=1/16, x=|ξ|²/K², W=clip((x−1)/3,0,1), U=clip((4x−1)/3,0,1), V=W−ρU, λ=19νK²/8, r_K=(|ξ|²−19K²/16)V≥0. b0=P_{≥Q}u, c=P_{<H}b0, h=b0−c, z=P_[8K/5,18K/5)b0. L=(15/16−V)P_{≥Q}, S=sym∇Lu. J(v)=<Vv,N(v)>, J_a=J(u)−J(b0), J_c=J(c), J_H=J(b0)−J_c. d_K=ν<h+z,r_K(h+z)>, R_low=<P_{<8K/5}u,r_K P_{<8K/5}u>. Z_K=<u,V u>/2. FEEDBACK41: g=N(b0)−N(c), f=N(u)−g+νΔu, A_K=<u,Lu>/2, I_K=<Lu,f>, G_K²=<g,Lg>. Egzaktno J_H=−<Lu,g>=−<h,Sh>−2<h,Sz>; D_K=d_K−J_H je RAW neto rezerva BRIDGE04. Nije nužno nenegativna. Ne poistovjetiti D_K s ukupnom disipacijom niti A_K s kritičnom energijom iz BRIDGE04 logova.

Minimalna kompozicija:
A_K'=I_K−J_H,
J_H'=−G_K²−<Lg,f>−<Lu,g'>,
D_K=d_K−I_K+A_K',
Z_K'+λ Z_K=J_a+J_c−νR_low−D_K.
Na intervalu [s,t], w=exp(−λ(t−r)):
∫w D_K=A_K(t)−w(s)A_K(s)+∫w(d_K−I_K−λ A_K).
Svi integrali koriste isti sat; ne kombinirati donor s drugim kernelom bez korekcije. Z_K+A_K=(15/16)||b0||²/2; stoga dodavanje dviju bilanci samo reorganizira energiju i ne stvara novu neovisnu zalihu. Ova kompozicija nije zatvoren skalarni model: I_K,g',J_a,J_c ovise o punom polju. Na A_K>0, G_K²=J_H²/(2A_K)+||g_L,perp||², gdje g_L,perp je dio √L g ortogonalan na √L u. Kod A_K=0 ne dijeliti. Negativni kvadrat nije dodatna viskoznost.

## 2. Egzaktna kompozicija preko kontinuuma K
C=||Λ^(1/2)u||²/2, B=||Λ^(3/2)u||²/2, Pcrit=<Λu,N>, C'=Pcrit−2νB. Ovdje C odgovara A iz BRIDGE04 workflowa, a ne A_K iz FEEDBACK41. Za fiksni modalni radijus p=|ξ|>0, iz COMPOSITE47: ∫V_K(p)dK=7p/12, ∫K² V_K(p)dK=p³/18; slijedi ∫Z_K dK=7C/12, ∫J(u)dK=7Pcrit/12. Po Q=K/4, L_K(p)=(15/16−V_K(p))1_{K≤4p}; V_K=0 za K≥2p. Zato ∫L_K(p)dK=(15/16)4p−7p/12=19p/6, ∫A_K dK=19C/6. ∫(Z_K+A_K)dK=15C/4; provjera da je riječ o istom spektru, ne dvjema nezavisnim zalihama.

Novi egzaktni koeficijent visokog i bufferskog viskoznog dijela. Taj dio nosi p≥8K/5, odnosno s=K/p≤5/8. Za 0<s≤1/2 vrijedi V=15/16, za 1/2≤s≤5/8 vrijedi V=(s^−2−1)/3−1/16. Stoga
c_d=∫_0^(1/2)(1−19s²/16)(15/16)ds+∫_(1/2)^(5/8)(1−19s²/16)((s^−2−1)/3−1/16)ds
=2804057/5898240.
Tonelli daje ∫d_K dK=2c_d νB. Cijeli crossing ostatak ima koeficijent c_R=7/12−19/(16*18)=149/288, pa ∫νR_low dK=2(c_R−c_d)νB, c_R−c_d=247463/5898240. U visokom/bufferskom bloku nalazi se c_d/c_R=2804057/3051520≈91.8905% integriranog crossing ostatka, ne 91.89% sve fizičke disipacije. ∫λZ_K dK=19νB/144. Integracijom Z bilance (Fubini uz dovoljne glatkoću, raspad i apsolutnu integrabilnost nelinearnih radova; npr. Schwartz u na promatranom glatkom prefiksu) slijedi
C'+(2−χ)νB=(12/7)∫_0^∞(J_a+J_c−D_K)dK,
χ=(24/7)c_d=2804057/1720320, 2−χ=636583/1720320≈.370037551153.
Isti rezultat provjeren iz J_a+J_c−D_K=J(u)−d_K. Kompozicija je egzaktno prepisivanje kritične bilance, ne novi neovisni zakon očuvanja. Dodavanjem donorske bilance i integriranjem dobiva se dodatna provjera (15/4)C'+(7/6)νB=∫(J_a+J_c+I_K)dK. Dimenzije fizičkih R³: A_K,Z_K L_phys^5/T²; d,D,J,I L_phys^5/T³; C L_phys^4/T², B L_phys²/T²; dK L_phys^−1, χ bezdimenzijski.

Dovoljan uvjet: ako je D_K≥η d_K za sve K i relevantna vremena, s konstantom 0≤η≤1, tada
C'+[2−χ+ηχ]νB ≤ (12/7)∫(J_a+J_c)dK.
Može se umjesto uniformne η koristiti samo dokaziva integrirana ograda ∫D_K dK≥2η c_d νB, ili zadržati puni potpis D. Ako je ∫_0^T[∫(J_a+J_c−D_K)dK]_+dt konačan, kritična C ostaje omeđena i B vremenski integrabilan do T; standardna kritična Soboljevljeva/interpolacijska Serrinova kontrola daje nastavak glatkog rješenja. Nije dokazana apriorna konačnost tog integrala. Uz D_K≥0 dovoljan je isti uvjet samo na ∫(J_a+J_c). Konačna ukupna energija sama nije dokaz tih premisa. FEEDBACK41 negativna kontrola i RAW-SCHUR35 mala ν ostaju; ne pretpostavljati univerzalnu pozitivnost rezerve.

Egzaktna reprodukcija racionalnog koeficijenta (Python standardna biblioteka):
```python
from fractions import Fraction as F
def p0(s): return F(15,16)*(s-F(19,48)*s**3)
# integrand second branch = 1/(3s²) - 19/24 + (19/16)*(19/48)*s²
def p1(s): return -1/(3*s)-F(19,24)*s+F(361,2304)*s**3
cd=p0(F(1,2))-p0(F(0))+p1(F(5,8))-p1(F(1,2))
assert cd==F(2804057,5898240)
assert F(149,288)-cd==F(247463,5898240)
chi=F(24,7)*cd
assert 2-chi==F(636583,1720320)
assert F(7,12)+F(19,6)==F(15,4)
```

## 3. BRIDGE04 audit stvarnih CI sažetaka, ne ponovljena DNS
Workflow .github/workflows/core-composite-bridge04.yml na 7f1b9cefda07326f09ed0fbd1caf2abe381db544 pročitan u cijelosti. Run 49159184851 5/5 success; seed −8125, ν=.002, T=2, 101 uzorak po putanji, K=2,4,6,8,12. Inicijalizacija iz istog 24³ Fourierovog polja s komponentnom potporom |k_i|<8; strogi |k_i|<N/3 rez. Provjereni stvarni job logovi 151223774532, 151223774580, 151223774181, 151223774449, 151223774544; sažeci JSON iz logova. 2525 cut-time dijagnostika, 2515 aktivnih po d>1e−12, 2093 s h_energy>1e−12. Nula negativnih uzorkovanih RAW rezervi. Na 48³ K8/K12 i 64³ K12 visoki h je neaktivan (buffer može biti aktivan), pa se jedinica normalizirane rezerve ne tretira kao dokaz aktivne apsorpcije. Na 96³ K12 96 aktivnih h snimaka.

96³, dt=.0025, iz izvornog sažetka izračunat D integral kao zbroj signed_viscous_integral i signed_deformation_integral, te omjer prema integriranom d. Trapezna kvadratura na uzorcima, ne intervalno certificirana:
|K|min D/d na aktivnim uzorcima|∫d|∫D|∫D/∫d|
|---:|---:|---:|---:|---:|
|2|.851203437|.442923629|.398426952|.899538715|
|4|.876720810|.372066587|.349778451|.940096377|
|6|.870035051|.304856545|.281940708|.924830754|
|8|.897182619|.250327335|.232506617|.928810339|
|12|.994743409|.165117329|.164555482|.996597291|
Ne zbrajati ove diskretne K kao neovisne energije, niti iz njih interpolirati uniformnu η na kontinuumu K. Maksimalni RAW split defekt u panelu 2.072e−14, maksimalni J replay 1.933e−12. Završna E na 96³ dt=.005/.0025 .494410176605/.494409848938, apsolutna razlika 3.276665e−7. Maks Q na 64³→96³ dt=.005 74615.6021→116887.9435 (+56.65%), rubni udio Q na 96fine .6671525. Stoga prostorna konvergencija visokih derivacija nije zatvorena; pozitivan potpis je uzorkovana opservacija, ne PSD svih smjerova ili puni viskozni prozor. BRIDGE04 ne pohranjuje A_K,I_K,g_L,perp iz FEEDBACK41 niti Fourierova polja u deklariranom trace/summary izlazu. Ne tvrdi se nova numerička provjera donor identiteta na BRIDGE04, samo egzaktna kompozicija i replay dostupnih agregata. Pet artifact metadata dostupno, ZIP bytes nisu preuzeti u ovom koraku. Ne ponavljati skupe DNS bez potrebe.

## 4. Provenance i sljedeći cilj
Izvori RAW-FEEDBACK41 (13c1e4c8300c9fee5c3a8d384d54020bfbf332), CORE-COMPOSITE52 (343539c67776fa51139b4d3709171ed102bffdcc), pinned BRIDGE04 workflow i CI run gore. HEAD na početku 700b719db5b494865bea25ecb01be5a89811f521, pred upis a97f82e91037fddc32e880f33c3d6a72c9939910 (RAW-PROJECTED42 replay); ne prepisivati paralelne nalaze. Ciljani analitički nastavak, ne potpuni audit svih grana; nema novog native CORE, DNS, PDF-a ili promjene rasporeda. Novi cilj: na punoj putanji mjeriti A_K,I_K,d_K,D_K i signed J_a+J_c uz isti sat i sve relevantne skale, kontrolirati continuum rep i PDE rezidual. Dokazati uniformnu vremensko-skalnu ogradu preostalog rada bez pretpostavljene buduće regularnosti. R³ OPEN.
