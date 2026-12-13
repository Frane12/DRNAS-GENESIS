# COMPOSITE38 — zajednička Gramova matrica više Gaussovih vrtloga
13.12.2026. Nastavak COMPOSITE37, BRIDGE31 i SIGNED30. Main prije upisa 125a58083e3a8c6ca640f8aae2ee640c640ff4b4; paralelni LIFETIME31 i COMPOSITE46 nisu prepisani. Neforsirani puni NS na R³, ν=.08, nenormirane fizičke norme, unitarni Fourier. Nema periodizacije, novog DNS-a, native Corea ili tvrdnje o općoj regularnosti. Globalni zaključci za određene podatke ovise o roditeljskom dovoljnom SIGNED30 kriteriju, koji nije neovisno stručno recenziran.

## 1. Opći Gramov račun
Za proizvoljan konačni broj Gaussovih vrtloga jednake početne širine, racionalnih amplituda A_i, osi α_i i središta c_i, neka v_i=A_i w^(-5/2) [α_i×(x-c_i)] exp(-|x-c_i|²/(2w)), w=1+2νt. Osi ne moraju biti međusobno okomite. v=sum v_i je solenoidalna toplinska referenca, ne puno NS rješenje. Definiraj F_ii=(v_i·∇)v_i, F_ij=(v_i·∇)v_j+(v_j·∇)v_i za i<j, te T_ii=v_i⊗v_i i T_ij=v_i⊗v_j+v_j⊗v_i. Puni neprojicirani izvor F=sum F_ij, T=v⊗v. Svaki član je vektorski ili tenzorski polinom puta Gauss; gradijent se dobiva diferenciranjem polinoma i Gaussova faktora.

Za dva takva člana f=P(x) exp(-β|x-c|²-o), g=Q(x) exp(-γ|x-d|²-p), β,γ>0, vrijedi
<f,g>=(π/(β+γ))^(3/2) exp[-o-p-βγ|c-d|²/(β+γ)] E[P(X):Q(X)],
gdje je X normalno raspodijeljen s m=(βc+γd)/(β+γ) i kovarijancom I/[2(β+γ)]. Očekivanje je konačan polinomski zbroj racionalnih momenata za racionalne parametre. Za jednokomponentni monom E[X^k]=sum_{j=0}^{floor(k/2)} binom(k,2j)m^(k-2j)(2j)!/[j!4^j(β+γ)^j]. Gram G_ab=<f_a,f_b> uključuje potpisane međusobne članove, a ||sum f_a||²=sum_ab G_ab. Ne pretpostavlja se sektorska ortogonalnost. Norme gradijenta i tenzora izračunate istim postupkom. Puni Leray nije aproksimiran: ||P F||₂≤||F||₂, ||∇P F||₂≤||∇F||₂, ||Λ^-1 P div T||₂≤||T||₂. To su gornje ograde projiciranog reziduala toplinske reference; nisu točne norme projiciranog izvora ni cijelog nelinearnog Picardova reziduala.

## 2. Izvršeni momentni audit
Tri geometrije (2,3,4 vrtloga), dvije širine w=1 i 6/5, tri vrste normi. Primjeri su potpuno zadani u gram38.py; uključuju kose osi (3/5,0,4/5), različita središta i negativnu amplitudu u četverovrtložnom primjeru. Svih 18 Gramovih matrica izračunato racionalnim polinomskim momentima, s vanjskim racionalnim ogradama π, exp i korijena. Za exp(-x) koristi se recipročni Taylorov red s geometrijskim ostatkom, znak koeficijenta uključen u intervalni produkt. Na w=1:
| N | Gram L² upper | omjer Gram/triangle | Gram gradijent upper | omjer | Gram tensor upper | omjer |
|---:|---:|---:|---:|---:|---:|---:|
|2|.520785238179|.541819977089|1.214163991764|.554006761771|.639538730572|.581825698454|
|3|.321817224596|.364209295330|.715938393829|.352126381783|.396294840016|.392746025977|
|4|.298146352906|.269368689313|.701143607358|.273117451126|.322221336606|.244379570281|
Omjer je gornja Gramova norma podijeljena zbrojem gornjih normi istih članova, ne omjer stvarne PDE pogreške. w=6/5 četiri vrtloga: omjeri .26105125,.26217390,.23428919. Ovo su evaluacije toplinske reference na dvije širine, ne kontinuirana intervalna evolucija općeg nelinearnog reziduala. Dodatno šest provjera dijagonalnih križnih normi prema formuli COMPOSITE36, dvije provjere ukupne toplinske L² norme i dvije odvojene plivajuće Gauss–Legendre kvadrature na [-8,8]^3 (64³,96³) četverovrtložnog početnog advekcijskog izvora; najveća apsolutna razlika 5.48006e-13, nije rigorozna ograda prostornog repa kvadrature. Dokazni integrali su cijeloprostorni.

## 3. Zasebni početni dovoljni globalni kriteriji
BRIDGE31 Jensenova ograda Acal(u)≤m_*||u||₂||∇u||₂/(2ν²), m_*<.638173, Acal=sup_sigma F_sigma/(ν² sqrt(sigma)). Gramom egzaktno ograđene početne norme za gore zadane tri i četiri vrtloga. Na nepromijenjenim amplitudama: gornje kritične vrijednosti 222.544883154 i 194.483556091, ispod konzervativnog SIGNED30 praga 294.8679; trokutaste ograde 665.440422335 i 924.772614158. Skaliranje cijelog podatka s 1.25 i 1.5 daje četiri neuspjela dovoljna početna testa (nije dokaz da stvarni Acal prelazi prag). To su dva početna dovoljna certifikata, ne dva netrivijalna vremenska ulaza. Nema pune generičke Picardove putanje za ove usporedive amplitude.

## 4. Certificirani prijelaz stvarno nesimetričnih trovr­tložnih podataka
Referenca p je COMPOSITE37 fullpicard za A=B=.62 i središta ±e_y. Stvarni početni podatak ima drugu os rotiranu na α=((1-m²)/(1+m²),0,2m/(1+m²)) i treći vrtlog amplitude eps, osi (3/5,4/5,0), središta (1,0,1). Gramom se točno ograđuju početne norme razlike e(0)=u0-p(0) (dva Gaussova člana). Potom se koristi roditeljski cijeloprozorski puni neodrezani rezidual referentne putanje, ne rezidual proizvoljne trovr­tložne Picardove reference. Simetrija se koristi samo za referencu; puna jednadžba razlike ne traži simetriju stvarnog u. Preneseni a,b i križni Duhamelovi momenti bez resetiranja. Početna donja ograda Acal(u0) iz F_.46=(||u0||²-||exp(.46Δ/2)u0||²)/2 i Gramova računanja na w=1,1.46. Donje vrijednosti iznad roditeljske gornje granice praga 294.8685762839. Tablica:
|m|eps|kraj prefiksa|početna donja|završna gornja|status|
|---:|---:|---:|---:|---:|---|
|0|.002|.075|301.816995739|294.757474216|ENTRY|
|.001|.002|.08|301.756525137|294.781669292|ENTRY|
|.002|.003|.1|301.775559764|294.751683543|ENTRY|
|.005|.005|.33904296875|301.757072167|306.591214033|BOUND FAILED|
|.01|.01|.295791015625|301.881358343|311.818601683|BOUND FAILED|
|.02|.02|.213037109375|302.214304406|322.319729564|BOUND FAILED|
234 prihvaćena prozora u šest konfiguracija, sve stroge racionalne apsorpcijske odluke provjerene. Tri vremenska ulaza. Ovi perturbacijski podaci imaju treći slabiji vrtlog; najveći uspješni m=.002 odgovara malom zakretanju oko .229 stupnjeva, a ne proizvoljno velikoj promjeni osi. Neuspjeh dovoljne ograde nije blow-up. Zasebno od dva početna kriterija u odjeljku 3. Ne tvrdi se da su velike nesimetrične reference vremenski certificirane.

## 5. Reprodukcija i otvorena obveza
evidence/CORE-COMPOSITE38: uz PYTHONPATH roditeljskih COMPOSITE37/36/35 i R3-33/34 izvršiti python gram38.py; python entry38.py; python audit38.py. SymPy za polinome, NumPy samo za plivajuću kvadraturu. Lokalno izvršeno; skripte Git blobovi gram38 dca435098042eccd51412da18c0d4c875333241f, entry38 6ce93071225676cb75c638add307fa2dc98a5487, audit38 6ef51e3d8bfdda97a42730bac9989caff8d80d50. SHA256 izlaza gram38_results.json 7a9279ad73f94eb0745f67b67e37e34b796e20a9d6298c94f5b709dfc7596a9b; entry38_results.json 5510f2ac8e834bc4993a21eb81f2ffc770e7997908a96923068f1d6718ccd410; audit38_results.json 71b22c77bdbf1ff78843dff8366e87fda1840bc2b091d002e3beccfe46eef48e. Sirovi rezultati lokalno; u JSON-u racionalne granice prema van na mrežu 10^-22 i ilustrativne float vrijednosti. Nema novog DNS-a, native Corea, izmjene PDF-a ili neovisne recenzije. Sljedeća obveza: intervalna Gramova ograda na cijelim vremenskim panelima, ne samo čvorovima, za puni generički Picardov izvor i njegov projicirani rezidual; zatim neperturbativni viševrtložni prijelazi i uniformni kritični budžet. Opći R³ OPEN.
