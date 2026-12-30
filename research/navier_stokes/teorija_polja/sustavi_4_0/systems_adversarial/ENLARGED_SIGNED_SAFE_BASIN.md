# DRNAS — prošireni sigurni bazen iz egzaktne ortogonalnosti nelinearnosti
30.12.2026. **Dokazana veća dovoljna klasa na R³. Opće preživljavanje izvan nje OTVORENO.** 
Nastavlja STATE_GRAPH_SAFE_BASIN.md i NORMALIZED_RESPONSE_PREDICTION.md. Neforsirani inkompresibilni NS, ν>0. U=||u||₂², Z=||∇u||₂², A=||Lu||₂², L=−Δ, N=−Π[(u·∇)u], P=⟨Lu,N⟩. Ista Sobolevljeva konstanta C_S kao prije, K=C_S^(3/2). Bez nove rezerve.

## 1. Sila je egzaktno ortogonalna brzini
Na svakoj stvarnoj glatkoj putanji
U′=−2νZ, Z′=2(P−νA), ⟨N,u⟩=0.
Za nenulti u, U>0, Z>0. Stoga
P=⟨Lu−(Z/U)u,N⟩, ||Lu−(Z/U)u||₂²=A−Z²/U≥0.
Ovo nije nova projekcija u jednadžbi fluida nego egzaktno sparivanje koje uklanja već nulti nelinearni rad.

Pritom
||N||₂≤||u||₆||∇u||₃
≤ C_S√Z · Z^(1/4) C_S^(1/2) A^(1/4)
=K Z^(3/4)A^(1/4).
Koristimo interpolaciju L²–L⁶ za ∇u, Sobolev za modul vektora/tensora i ||∇²u||₂=||Lu||₂ na R³. Leray je kontrakcija u L².

Slijedi
P≤K Z^(3/4) A^(1/4)√(A−Z²/U).  (1)
Prethodni apsolutni enstrofijski majorant izostavljao je zadnji centrirani faktor.

## 2. Optimalna čista algebra unutar te ograde
Stavimo Q=UZ, R=Q^(1/4)/ν i κ=UA/Z²≥1.
Iz pune energije i enstrofije
Q′=2[UP−ν(UA+Z²)].
Po (1),
Q′≤2ν Z²[KR κ^(1/4)√(κ−1)−(κ+1)].

Egzaktna polinomska faktorizacija
(κ+1)^4−16κ(κ−1)²=(κ²−6κ+1)²≥0
daje za sve κ≥1
κ^(1/4)√(κ−1)≤(κ+1)/2.
Algebarska jednakost moguća je pri κ=3+2√2 (ne tvrdi se da neka stvarna NS konfiguracija saturira i sve prethodne funkcionalne ograde).
Dakle
**Q′≤−2ν[1−(K/2)R](UA+Z²).**  (2)
Jedna potpisana vektor–sila veza povećava područje dokazane fizikalne kontrole.

## 3. Zatvoreni veći bazen i bezuvjetni glatki nastavak unutra
Definiraj
Q_c = (2ν/K)^4 = 16ν⁴/K⁴.
Ako Q₀<Q_c, tada δ=1−KQ₀^(1/4)/(2ν)>0. Dok je stvarni prefiks u strogoj zoni, (2) daje Q′≤0, pa iz prvog izlaska i kontinuiteta slijedi da zapravo ne izlazi i vrijedi
Q′≤−2νδ(UA+Z²)≤−4νδ Z²,
jer UA≥Z². 
Na svakom glatkom prefiksu
∫₀ᵗ Z² ds≤Q₀/(4νδ).  (3)
Nismo pretpostavili donju granicu U; Z može rasti i kad Q pada. Zato treba dovršiti nastavak, ne pozivati se samo na monotonost Q.

Iz već izvedene norme N (ili (1) uz √(A−Z²/U)≤√A) slijedi standardni
Z′≤2K Z^(3/4)A^(3/4)−2ν A≤(27K⁴/(128ν³)) Z³.
Zadnja konstanta nastaje maksimiranjem po A^(1/4)≥0. Za Z>0,
(log Z)′≤(27K⁴/(128ν³))Z².
Integriramo s (3):
Z(t)≤Z₀ exp[27K⁴Q₀/(512ν⁴δ)].
Ako Z=0, u=0 i jedinstvenost daje nultu budućnost. Zato vrijedi uniformna H¹ ograda na svim konačnim prefiksima, a standardni jaki H¹ kriterij nastavka daje T_max=∞.
Nijedan zaključak o budućoj regularnosti nije upotrijebljen prije te ograde.

Rub Q₀=Q_c, u₀∈H^s, s>5/2, u₀≠0: L²–L⁶ interpolacija za g=|∇u₀| je stroga. Jednakost u Hölderu tražila bi da g bude konstanta na nenultom skupu, tj. gotovo svugdje uzima samo vrijednosti 0 i c>0. Budući da je ∇u₀ kontinuiran, a R³ povezan, to je nespojivo s nenultom L² normom. Dakle ||N(u₀)||₂<K Z₀^(3/4)A₀^(1/4). Ako je centrirana gradijentna norma nula, P=0 i Q′<0 direktno. Inače strogo u (1) i (2) daje Q′(0)<0. Lokalna jaka egzistencija i derivacija Q zato na dovoljno malom pozitivnom t dovode u Q<Q_c; prethodni dokaz daje globalnost. Nulti fluid je trivijalan. 

**Teorem:** Q₀≤16ν⁴/K⁴ jamči globalno glatko rješenje unutar zadane klase. U strogoj zoni slijedi i eksplicitna ograda
Q(t)≤Q₀/[1+(4νδ Q₀/U₀²)t]
jer Z²=Q²/U²≥Q²/U₀². Tako se i svaki stari manji strogi prag doseže u konačnom vremenu. To je globalna regularnost stanja, **ne** tvrdnja da su sve perturbacijske Q_u forme nenegativne unutar proširene zone. Stari kontraktivni bazen i zakon ostaju zamrznuti.

## 4. Koliko je poboljšanje i što je novo potrebno preživjeti
Stari DRNAS prag Q_old=ν⁴/(16K⁴) bio je konzervativni dovoljni uvjet za kontrakciju svakog solenoidalnog perturbacijskog smjera. Q_c/Q_old=256. U bezdimenzijskom R prostoru polumjer se povećava četiri puta. Ovo nije usporedba s optimalnim poznatim kriterijem niti tvrdnja o novosti praga u literaturi.

Poštena dodatna usporedba: iz standardnog skalarnog majoranta Z′≤(27K⁴/(128ν³))Z³ i ∫Z≤U₀/(2ν), bez centriranog faktora, slijedi globalnost za Q₀<256ν⁴/(27K⁴). Novi prag Q_c je veći za faktor 27/16 od te konkretne ograde s istim K. Za klasiku enstrofijske optimizacije vidi Lu–Doering (2008), https://iumj.org/article/4718/ (ne pripisujemo tom radu ovaj konkretni produktni dokaz ili prag).

Na svakoj stvarnoj putanji koja još nije dosegnula Q≤Q_c, 
(U²)′=−4νQ≤−4νQ_c.
Stoga novi dovoljni horizont preživljavanja iz proizvoljnog početnog stanja:
**T_c(U₀)=U₀²/(4νQ_c)=K⁴U₀²/(64ν⁵).**
Ako T_max>T_c, putanja mora do tada dosegnuti zatvoreni veći bazen, jer inače U(T_c)²≤0, pa je u(T_c)=0, također u bazenu. Obratno, globalna putanja svakako preživi horizont i ulazi. Za svakog hipotetskog singularnog fluida vrijedi T_max≤T_c i Q>Q_c na cijelom glatkom prefiksu. T_c je 256 puta kraći od starog dovoljnog horizonta T_B=4K⁴U₀²/ν⁵. Nije dokazana donja ograda T_max≥T_c za sve ulaze. Za strogo q_c rub koristimo prethodni dokaz kroz stvarni lokalni prefiks.

Dodatno, svaki nenulti rubni početni oblik Q=Q_c ima dokaziv strogi pad ispod Q_c u nekom malom konačnom vremenu. Iz punog rezidualnog pokrova (ili lokalne H¹ stabilnosti) slijedi otvoreno susjedstvo tog stanja koje glatko postoji do istog vremena i ulazi u prošireni bazen. Ono sadrži i stanja s Q>Q_c: dovoljno malo povećanje amplitude ruba daje takve ulaze. To dokazuje klase preživljavanja **i izvan** novog skalarno zadanog bazena, ali radijus ovisi o stvarnom početnom obliku; nema uniformne margine nad cijelim rubom bez dodatnog dokaza.

## 5. Precizan preostali fizički sektor
Iz (1), za Q′>0 nužno je
(κ+1)^4 < K⁴ R⁴ κ(κ−1)².
To je univerzalno sektorsko ograničenje: za dani R, i previše uski i previše široki omjer A U/Z² ne mogu hraniti rast Q čak prema ovoj gornjoj ogradi. Središte maksimalne algebarske efikasnosti κ=3+2√2. Nije dopušteno pretpostaviti da stvarna putanja izlazi iz ovog sektora.

Zadržimo stvarni potpis
χ(t)=P/[ν(A+Z²/U)],
tada
Q′=2ν(UA+Z²)(χ−1).
Može se rastaviti χ=θ KR κ^(1/4)√(κ−1)/(κ+1), gdje je θ=P/[K Z^(3/4) A^(1/4)√(A−Z²/U)]∈[−1,1] kada nazivnik nije nula. Kad centrirana norma nestane, P=0, χ=0 egzaktno: ne dijelimo s nulom. θ uključuje i veličinu stvarne Lerayeve sile i njezinu potpisanu orijentaciju; nije slobodan parametar. 

**Preostala meta za opće zatvaranje:** iz pune povijesti izvesti dovoljnu kumulativnu kontrolu stvarnog sektora χ>1 zajedno s negativnim sektorom, i dokazati preživljavanje do T_c ili ulazak prije njega. Lokalne gornje ograde ne zabranjuju beskonačan rast R i geometrijsku regeneraciju. Ne pretpostavljati njihov pad, ne zamijeniti cijelu dinamiku ekstremalnim skalarnim ODE-om.

DOKAZANO: (1)–(3), prošireni bazen uključujući rub, eksplicitna stroga H¹ ograda, kraći dovoljan horizont i postojanje nekih otvorenih klasa izvan praga. 
OTVORENO: univerzalno preživljavanje izvan svih dokazanih klasa. ¾D₃ netaknuto. Globalna regularnost OTVORENA.
