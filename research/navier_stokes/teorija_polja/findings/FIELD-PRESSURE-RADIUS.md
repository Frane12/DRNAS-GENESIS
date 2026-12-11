# FIELD-PRESSURE-RADIUS — prostorni doseg tlačnog napajanja
11.12.2026. Nastavak FIELD-PRESSURE-FEEDBACK. Egzaktne ograde za glatki konačnoenergijski R³ i četiri završena periodička pilot proračuna. Opći R³ UNKNOWN.

## 1. Analitika na R³
Za glatko solenoidalno u, bez sile, ν>0, uz odgovarajuće opadanje i Newtonovu normalizaciju tlaka, g=tr((∇u)²)=|S|²−|ω|²/2, −Δp=g. Hess p = −gI/3 + PV ∫ K(x−y)g(y)dy, K(z)=(3zzᵀ/|z|²−I)/(4π|z|³), ||K||op=1/(2π|z|³). Ovdje se rastavlja sam Hessov kernel, ne Hess prostorno odrezanog potencijala (derivacije pomičnog reza bile bi dodatni članovi).
Za fiksni fizički R>0, Hfar(x,t)=∫_{|z|>R} K(z)g(x−z,t)dz. |g|≤|∇u|²_F pa sup_x ||Hfar||op≤||∇u||₂²/(2πR³).
E(t)=1/2∫|u|², E'(t)=−ν||∇u||₂², stoga ∫₀ᵀ sup_x||Hfar||op dt ≤ [E(0)−E(T)]/(2πνR³)≤E(0)/(2πνR³). Vrijedi uniformno za pomične točke i segmentne prosjeke u intervalima glatkoće, ne ovisi o mogućem singularnom vremenu. Tako i ∫|Pσ,far|dt ima istu ogradu. SI: g,H [s⁻²], E [m⁵/s²] pri jediničnoj gustoći, ν [m²/s], desna strana integrirane ograde [s⁻¹]. Ne tvrditi konačnu brzinu tlačnog odziva, niti oštru fizičku granicu. Nije ograda bliskog dijela niti ukupnog gradijenta.
Srednja vrijednost K po svakoj sferi je nula. Hnear,dev=∫_{|z|≤R} K(z)[g(x−z)−g(x)]dz. Uz modul kontinuiteta ω_g(r)=sup_{|x−y|≤r}|g(x)−g(y)| slijedi ||Hnear,dev||∞,op≤2∫₀ᴿ ω_g(r)/r dr; ako g Lipschitz, ≤2R||∇g||∞. Kontaktni izotropni dio −gI/3 ostaje. Svi članovi [s⁻²]. Ovo izdvaja blisku Dini regularnost izvora kao otvorenu metu, ne kontrolira je iz E0. Standardni Newtonov kernel i energetska ograda, ne tvrdnja novog teorema regularnosti.

## 2. Numerika — periodički diskretni operator
Puna NS dinamika na T³ 2π, isti random seed 413 i TG perturbacija, čestice seed 1415, 288 parova, ν=.03, dt=.025, zapis .05. N32 oba polja do T=2; N48 oba do T=1. Pokušaji T4 u 4 paralelna procesa i random N48 T2 prekinuti prije završnog NPZ, ne računaju se kao dovršeni. Nema novog dt-halvinga. 
Diskretni periodički Hessov kernel K_N=real IFFT(−k_i k_j/|k|²), zero mode 0. Četiri težine χ_.6, χ_1.2−χ_.6, χ_2.4−χ_1.2, 1−χ_2.4; χ_R=1−3z²+2z³, z=clip((ρ/R−.8)/.4,0,1), ρ periodička minimalna udaljenost. Razdioba glatka, prijelazi .8R–1.2R, ne oštri prsteni. Množenje diskretnog kernela prostornim težinama, FFT konvolucija s dealiasiranim g, 6 Gauss-Legendre točaka duž segmenta uz periodičku kubičnu spline interpolaciju. Pσ,j=−nᵀ H̄_j n, J'_j=−2L·(r×H̄_j r). Zbroj rekonstruira diskretni Hessov operator, ne neovisno certificirani kontinualni prostorni kernel; diskretni kernel može imati ne-lokalne oscilacije. Težine centrirane oko svake točke segmenta, ne oko detektirane jezgre. Bez tvrdnje da su radijusi univerzalni ili da vrijedi R³ ograda izravno u ovoj periodičkoj dijagnostici.

## 3. Rezultati (prosjek dvaju uzoraka pri σ>0→σ≤0)
|polje|N|T|obrat|prosjek P po 4 pojasa|dominantan negativni pojas 1/2/3/4|norm. defekt P|
|---|---:|---:|---:|---|---|---:|
|random|32|1|23|−.213773/−.147152/−.138394/−.014760|12/6/5/0|.000602176|
|random|48|1|23|−.212853/−.148090/−.138437/−.014748|12/6/5/0|.0000975540|
|TG|32|1|40|−.419232/−.268218/−.278876/+.025156|17/9/14/0|.001702913|
|TG|48|1|40|−.418644/−.268182/−.279550/+.025167|17/9/14/0|.000291590|
|random|32|2|55|−.261051/−.160708/−.163044/−.021397|29/12/14/0|.001662230|
|TG|32|2|77|−.345812/−.267283/−.216922/+.015213|33/26/18/0|.007412033|
Dominantni = argmin potpisanih doprinosa u bracketu; nije uzročnost. Zajednički T1: 63 bracketova po mreži, ista ukupna raspodjela kategorija po poljima; ne tvrdi se da su pojedinačni događaji upareni identično bez takvog audita. Do T2, N32: 62/132 najbliži, 70/132 srednji, 0/132 najudaljeniji. Najudaljeniji negativan 41/55 i 25/77; udio apsolutnih doprinosa 4.848% i 2.894% u dvama poljima. To je uzorkovana dijagnostika, ne ograda za sve konfiguracije. 
P defekt = L² norm(sum_j P_j−direct P)/L² norm(direct P) preko svih uzoraka/parova, J analogno. J defekti N48 T1 random .0000522081, TG .0013075863; N32 T2 random .003594369, TG .055119771. Najveći globalni energetski defekt <4.09e−9, div RMS ≤2.051e−15. N48 T1 prosječni doprinosi pojasa bliski N32, ne potpuna konvergencija; J na grubljem TG T2 slabiji. Tlak nije fizički isključen. Nema nezavisne statističke validacije, native Core ni runtime izmjena.

## 4. Reprodukcija i nastavak
Lokalna arhiva DRNAS_pressure_radius_pilot.zip SHA256 d189b264ec7fbc8657f5537b21ec922e5c2aae2ee5dd0a2267ba7cf23b197c5c; četiri NPZ, radius_test.py, audit_radius.py, audit.json, SHA256SUMS i završni logovi. Sirovi podaci lokalni. Reprodukcijski kod u arhivi; osnovni solver na mainu u evidence/FIELD-PRESSURE-FEEDBACK. Pokrenuti radius_test.py s argumentima 32 .025 .03 random 2; 32 .025 .03 tg 2; 48 .025 .03 random 1; 48 .025 .03 tg 1; audit_radius.py. Sljedeće N48 T2/T4 uz checkpoint, N64, vremenska kontrola i druga ν/sjemenke; skale reza mijenjati, provjeriti periodički kernel neovisnom kvadraturom; definirati stvarnu jezgru vrtloga i radijus prema lokalnoj skali. Analitički: kontrolirati bliski beztragovni Hess preko usmjerene koherencije i modula g, uz očuvanje energetskog budžeta. Opći R³ UNKNOWN.
