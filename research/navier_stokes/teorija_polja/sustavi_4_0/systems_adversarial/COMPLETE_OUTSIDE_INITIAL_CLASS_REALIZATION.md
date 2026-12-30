# Fizikalno sito: svih 210 vanjskih početnih oznaka stvarno je ostvarivo

30.12.2026. **GLOBAL REGULARITY — OPEN.** Nastavak UNIVERSAL_RESPONSE_CLASS_SAT_MATRIX i GLOBAL_HIERARCHY_AND_TAIL_LIVENESS. Ovdje nije pogađanje numeričkih skalarnih vrijednosti, nego egzaktna konstruktivna teorema o stvarnim legalnim ulazima u originalni R³ NS. Nema novog DNS-a. Bez trošenja ¾D₃.

## 1. Što se ovdje dokazuje

U našoj zaključanoj 361-oznaka matrici ima 210 algebraički dopuštenih oznaka izvan sigurnoga bazena (7 globalnih G × 6 lokalnih L × 5 spektralnih F). **Tvrdnja:** za svaki od tih 210 kodova postoji stvarno C∞_c solenoidalno početno polje u R³, proizvoljna fiksna ν>0, čija jedinstvena lokalna jaka NS evolucija ima upravo taj početni kod. To nije tvrdnja o poznatoj budućnosti svih članova klase.

Štoviše za 5 od 6 lokalnih oznaka (sve osim L2=(α=0,g=0)) izvod daje osnosimetrične podatke bez swirla, pa 175 od 210 kodova ima egzaktno globalno regularne svjedoke po [Gallay–Šverák](https://www.numdam.org/item/CML_2015__7_2_67_0/). Svih 35 izvan-basin rastućih L5 kodova su među tim 175. Za L2 konstrukcija je legalan glatki početak sa swirlom; ne tvrdi se globalnost tog svjedoka. Dokaz nije namješteni scalar ODE ili nova fizika.

Preostalih 150 unutar sigurnog bazena ostaju algebarski dopuštene oznake; svako legalno polje koje ih stvarno ostvaruje već je regularno po bazenskoj teoremi. Ovdje se ne tvrdi stvarna realizacija svih 150. Zato je relevantno za singularnost riješena CIJELA početna vanjska matrica: nijedan njezin kod nije sam po sebi fizički nedopušten. Ograda mora razlikovati stvarnu povijest, ne samo početni kod.

## 2. Šest točno određenih lokalnih peak modula

Neka f=v_G iz SIGNED_MINIMUM_ACTIVE_SCALE, solenoidalno no-swirl Gaussovo polje zadano osnosimetričnom streamfunction ψ=r² z exp(−(r²+z²)/2). Uzmi glatki radijalni cutoff ψ_R=χ_Rψ, χ_R=1 na dovoljno velikoj kugli koja sadrži cijele maksimalne prstene, 0 izvan još veće kugle. Odredi h_R iz iste streamfunction formule
    u_r=−ψ_z/r, u_z=ψ_r/r, u_θ=0.
Glatko i na osi jer je streamfunction r² puta glatka osnosimetrična funkcija. Točno kompaktna solenoidalnost. h_R→f u svim H^m normama i C^m za konačan m, jer niti jedna gradijentna Gaussova komponenta ne raste u repu pri kontroliranim derivacijama cut-offa. Za dovoljno velik konačni R, w na promijenjenoj vanjskoj regiji strogo je manji od originalnog maksimuma. Unutar kugle polje je IDENTIČNO f, pa lokalni peak geometrija i svi potrebni derivati na vrhovima ostaju točno isti.

Na takvom h_R neka a_c=(1−s₀/2)exp(−s₀/2)>0, s₀=(11−√65)/2. Za f i h_R na vrhovima α_f=−a_c, d=7. Za a>0, u=±a h_R:
    α_+=−a a_c, α_-=a a_c, g_+=−a a_c−7ν, g_-=a a_c−7ν.
Time egzaktno ostvarujemo:
- L0=(−,−): +a h_R;
- L3=(+,−): −a h_R za 0<a<7ν/a_c;
- L4=(+,0): −(7ν/a_c) h_R, točan simbolički prag, ne decimala;
- L5=(+,+): −a h_R za a>7ν/a_c.

L1=(0,−): uzeti umjesto prethodne streamfunction `ψ₀=r² exp(−(r²+z²)/2)`. Tada u_r=r z G,u_z=(2−r²)G, ωθ=r(5−r²−z²)G. Za fiksni s=r²+z², najveći r=√s, pa globalni maksimum |ωθ| doseže z=0 pri s=4−√11 (drugi kandidat 4+√11 ima strogo manju vrijednost: mala grana daje >2, velika <1; lako iz 3.3<√11<3.4). Na tom ekvatorijalnom prstenu α=u_r/r=0, a d≥|∇ξ|²=1/r²>0 ⇒ g<0. Streamfunction cutoff kao gore zadržava točan vrh i njegovu neutralnu α. No-swirl.

L2=(0,0): kompaktni točan solid-body modul s no-slip-free prostorom, bez uvjeta na fizičkoj granici jer je cijeli R³. Neka R=|x| (razlikovati cilindrični r), u=a φ(R) (−y,x,0), a>0. To je solenoidalno za radijalnu φ. Izaberi C∞ φ koja je 1 na R≤1, monotonije pada strogo ispod 1 za R>1 i prvo zadovoljava 0≤−Rφ′≤3φ, s repom reda R^-3. Npr. eksponencijal integrala glatke log-radijalne funkcije između 0 i 3, 0 unutar 1 i 3 izvan fiksne kugle. U tom području egzaktno
    |ω|²/a²=4φ²+r²[(φ′)²+4φφ′/R]≤4φ².
Udaljeni rep kompaktificirati dodatnim glatkim cutoffom χ(R/L), s |R∂Rχ|≤C_χ. U završnom annulu iz |ω|≤a(2φ+3φ+C_χ φ)<2a za L dovoljno velik slijedi da nema novog vrha. Na plato R≤1 u je točno kruto rotirajuće polje, ω=2a e_z, S=0, ξ konstanta, d=0, g=0. Na rubu platoa derivacije glatko ostaju iste. Izvan platoa vrh strogo manji. Tako L2 je egzaktno legalan kompaktni ulaz, a ne tvrda singularna granica. Taj se ulaz ne mora dugo održavati (t>0 puni NS analitičnost ne dopušta kompaktno polje); ne zahtijevamo da ostane solid body. Sadrži swirl, zato samo dokaz lokalne regularnosti.

Svi moduli su C∞_c. Za bilo koji od šest modula možemo povećati M proizvoljno transformacijom u_λ(x)=λu(λx) (ista ν): M→λ²M, α,d,g svi se skaliraju λ², znak i egzaktne nule ostaju. Ovo je stvarno novi dopušteni početak; nije spajanje neovisnih dijelova buduće evolucije. Neka u_c bude odabrani glavni peak modul skaliran da mu M veći od svih pomoćnih paketa.

## 3. Dva prostorna kontrolna pojasa koja realiziraju sve globalne/spektralne sign kombinacije

Uzmi referentni kompaktni no-swirl h=h_R iz §2, za dovoljno veliki R tako da
    P₂(h)<0, P₄(h)<0,
što slijedi iz konvergencije izvornim auditiranim Gaussovim momentima. Zapiši p₂=−P₂(h)>0,p₄=−P₄(h)>0. Puni P_j=⟨Λ^j u,−Π(u·∇u)⟩, j=2,4.

Odaberemo amplitude B=2000ν (vrijednost za auditable Gaussian limit, §4), dvije prostorne frekvencijske skale λ_1=1,λ_2=2, i N parova u svakome. Svaki par na skali λ_i ima jedan minus paket i jedan plus paket:
    −B√(1+x_i) h(λ_i(x−z_{i,k,-})),
    +B√(1−x_i) h(λ_i(x−z_{i,k,+})),   |x_i|≤1/2.
Sve centre postaviti na z-os, razmaknuti tako da su svi kompaktni oslonci strogo disjunktni, i da ne sijeku glavni modul u_c. Konačno mnogo paketa, nikakva beskonačna energija. Glavni modul skalirati prije izbora N tako da M_c>2 B√(3/2) M_h, pa je stvarni globalni vrh upravo glavni. Zbog disjunktnih oslonaca u, ∇u, curl, viskozna zakrivljenost i početni g na glavnom modulu OSTAJU ISTI. Puni tlak je od ukupnog polja (ne zbroj autonomnih evolucija). Na t=0 curl jednadžba određuje stvarni lokalni prvi derivat bez neovisnog namještanja tlaka.

**Puna egzaktna aditivnost ovih određenih integralnih poslova na t=0:** za j=0,2,4,6 kvadratni momenti M_j=||Λ^(j/2)u||² imaju lokalne integralne izraze (U,Z,A,||∇Lu||²), te se na disjunktnim osloncima točno zbrajaju. P₂ i P₄ su kubične kontrakcije u punom Lerayu; zbog solenoidalnog lokalnog testa L u i L²u ortogonalnost tlačnom gradijentu je egzaktna u cijelom R³ sparivanju. Nelinearni (u·∇)u nema cross terme na disjunktnim osloncima. Dakle ta dva P se TOČNO zbrajaju, ne samo u limesu udaljavanja. Tlak ipak određuje kasniju interakciju, ostaje puni nelokalni tlak. Ne zbrajati kasnije putanje.

Za paket amplitude a i prostorne skale λ:
    M_j(a h(λ·))=a²λ^(j−3) M_j(h),
    P₂(a h(λ·))=a³ P₂(h), P₄(a h(λ·))=a³λ² P₄(h),
s potpisanim a. To su obična prostorna pravila početnih integralnih veličina (nije proizvoljna dinamika).

Stoga su U,Z,A,M₆ ukupnog u₀ *neovisni o x₁,x₂*, jer par ima (1+x)+(1−x)=2:
    M_j=M_j(u_c)+2 N B² M_j(h)(1+2^(j−3)).
Puni P su
    P₂=P₂(u_c)+p₂ N B³[D(x₁)+D(x₂)],
    P₄=P₄(u_c)+p₄ N B³[D(x₁)+4D(x₂)],
    D(x)=(1+x)^(3/2)−(1−x)^(3/2).
D je strogo rastuća, neparna i preslikava [−1/2,1/2] na [−d₀,d₀], d₀>7/5.

Za dane Z,U,A i V=ν(M₆/A−A/Z)>0 odaberi CILJNE KONTRAKCIJE, definirane stvarnim momentima:
    globalni T_G∈[−νA, 0, νA/2, νA, ν(A+Z²/2U), ν(A+Z²/U), 2ν(A+Z²/U)]
    (redom G0..G6),
    spektralni T_F∈[−V,0,V/2,V,2V]
    (redom F0..F4),
    zahtijevamo P₂=T_G, P₄=A(T_G/Z+T_F).
Ovo su ciljane vrijednosti za KONSTRUKCIJU stvarnog početnog polja, ne pretpostavljeni proizvoljni temporalni izlazi. P₂,Y,J i P_D,S_D time automatski imaju točno tražene predznake uključujući nule, jer A,Z,U>0 i V>0. Nema numerical tolerance.

Iz stvarnih kompozitnih formula, definiraj
    c₁=(T_G−P₂(u_c))/(p₂ N B³),
    c₂=(A(T_G/Z+T_F)−P₄(u_c))/(p₄ N B³).
Riješi točno 2×2 sustav za D₁,D₂:
    D₁=(4c₁−c₂)/3, D₂=(c₂−c₁)/3.
Ako oboje leže u (−d₀,d₀), jedinstveno x_i=D^−1(D_i)∈(−1/2,1/2). Tako izrađeno polje ima P₂,P₄ TOČNO, ne samo aproksimativno. To je potpuna povratna konstrukcija od željene dopuštene oznake do legalnog prostornog polja.

## 4. Rigorozna provjera dometa kontrole za SVE 35 globalno/spektralnih kombinacija

Za f=v_G prethodno egzaktni momenti /π^(3/2)=7/4,63/8,693/16,9009/32 za j=0,2,4,6, a p₂,p₄/π^(3/2)=[32/27,416/27](2/3)^(3/2). Kada N→∞ uz fiksni B i odabrani glavni u_c, M_j/(NB²)→2M_j(h)(1+2^(j−3)). Svi ciljani c₁,c₂ konvergiraju konačnim izrazima reda ν/B (glavni momenti i P_j /N nestaju). Za idealni f, uz B/ν=2000, audit [audit_compact_packet_realization.mjs](audit_compact_packet_realization.mjs) stvarno je izveden BigInt racionalnom aritmetikom na svih 35 parova, koristeći (2/3)^(3/2)∈(.544,.545) iz kvadrata. π^(3/2) se poništava. Svi granični D_i linearni su u 1/c i ekstremi se ostvaruju na racionalnim rubovima c. Racionalno certificirane stroge ograde:
    |D₁|<3/4,   |D₂|<1/8,    d₀>7/5.
Najviše omeđene vrijednosti približno .698794 i .098184. Bitna STRUKTURNA MARGINA, ne decimalni fit. (Za d₀ koristimo sqrt(3/2)>1.22 i sqrt(1/2)<.71, pa d₀>1.475>7/5.)

Sada h kompaktni cutoff iz §2 dovoljno blizu f u svim potrebnim momentima; po kontinuiranosti ograda npr. |D₁|<1, |D₂|<1/2 ostaje u limesu N→∞ za svih 35. Odabiremo konačno N dovoljno velik da iste stroge margine još vrijede za svih 35 ciljeva i svih 6 unaprijed odabranih glavnih modula. M_j i P_j glavnoga modula jesu fiksni konačni brojevi, ne ovise o N. Povećavanjem N doista Q=UZ→∞, pa je svaki konstruirani ulaz izvan sigurnoga bazena. To je rigorozni egzistencijski odabir konačnog R i N, ne tvrdnja da su navedeni točni numerički R,N pronađeni ili da je izvršen DNS od više tisuća paketa. Svi jednakosni kodovi dobivaju se egzaktno invertiranjem D, ne uvodimo decimalnu toleranciju.

Tako za svaki od 7×6×5=210 kodova biramo glavni modul L i dva kontrolna x_i prema G,F. Svaki je stvaran kompaktni glatki solenoidalni početni uvjet. Svih 210 **PHYSICAL_INITIAL_WITNESS (analitički dokaz postojanja)**. Za 5 lokalnih modula cijeli zbroj no-swirl → svi njihovi 175 svjedoka globalno regularni; 35 swirl L2 je lokalno legalno, globalno nije tvrđeno. Posebno svih 35 rastućih L5 izvan bazena već je stvarno globalno regularno na konstruiranom svjedoku. To ne kaže da svi članovi tih klasa jesu globalno regularni.

## 5. Rezultat sita i gdje mora biti pravi dokaz

| Razina | Točan status |
|---|---|
| 4014 od 4374 formalnih nenultih riječi | UNSAT prema prethodnim egzaktno dokazanim nužnim zakonima |
| 210 vanjskih SAT kodova | svih 210 dokazano ima LEGALNO stvarno početno polje |
| 35 rastućih vanjskih L5 | svih 35 ima dokazano globalno glatkog no-swirl svjedoka |
| 150 unutarnjih sign kodova | algebraički SAT; bilo koji ostvareni član siguran po bazenskoj teoremi; realizacija svakog koda nije ovdje određena |
| 209 singleton terminalnih vanjskih repova | UNSAT iz cijele povijesti, ne iz t=0 |
| rekurentni vanjski repovi G6/F4/L5 | nužne klauzule i zajednička κ bilanca, globalni ishod OTVOREN |

**Posljedica za fiziku:** sama početna potpisana kombinacija ne može isključiti niti jedan od 210 vanjskih kodova; postoji stvarni fluid koji ga u t=0 ostvaruje. Točniji rječnik može uvesti nove funkcionalne informacije i podklase, ali ne smije proglasiti ovaj stvarno ostvareni kod neprihvatljivim. Usporedba s punim rješenjem otkriva razliku: početna mogućnost, stvarna vremenska ponovljivost i neograničena kritična obnova nisu ista stvar. Nije dopušteno iz analitičke konstrukcije početka zaključiti da spojene komponente imaju zbroj budućih putanja; puni NS tlak ih kasnije povezuje. Ne postoji ovdje dokaz singularne putanje niti globalnosti svih, ali je egzaktno isključena nada da će sito SAMIH OVH početnih znakova eliminirati dodatne vanjske klase. Sljedeći prioritet: dinamički same-history filteri, pre-basin podklase s dokazivim ulaskom, zajednički potpis κ i kritične regeneracije. ¾D₃ netaknuto.
