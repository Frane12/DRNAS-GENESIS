# DRNAS — invariantni trzaj i termalna cijena stvarne jojo obnove

30.12.2026. GLOBAL REGULARITY — OPEN. Nastavak JERK_JOJO_SIGNED_TIME_LAG_BRIDGE.md. Ista puna neforsirana 3DNS, ν>0; bez novih rezervi, ¾D₃ netaknuto. Razlikovati dijagnostiku i dokazane ograde na glatkim prefiksima od univerzalnog nastavka prema T*.

## 1. Odvojiti mjerenu promjenu energije od promjene koordinata

Neka je T fiksni samoadjungirani Fourierov filtar (uključujući Λ^{1/2} uz eventualni rez), q=Tu, F=||q||₂²/2. Na glatkom prefiksu F″=||q_t||²+〈q,q_tt〉. U koordinatama y=x−a(t) iste putanje q^a(y,t)=q(y+a(t),t), c=a′:
 q_t^a=(q_t+c·∇q)(y+a,t),
 q_tt^a=(q_tt+2c·∇q_t+(c·∇)²q+c′·∇q)(y+a,t).
 Znakovi se obrću ako se odabere druga konvencija translacije; F,F′,F″ su isti. Integracija po dijelovima:
 ||q_t^a||²−||q_t||²=2c·b+cᵀGc,
 〈q^a,q_tt^a〉−〈q,q_tt〉=−2c·b−cᵀGc,
 b_i=〈q_t,∂_i q〉, G_ij=〈∂_i q,∂_j q〉.
 Član s c′ točno nestaje jer 〈q,∂_i q〉=0. Puni tlak i transport ostaju u transformiranoj jednadžbi; nije dopušteno pretvoriti pokretni koordinatni sustav u nepokretnu jednadžbu bez drift člana.

DOKAZANO: b∈im G (svaki n iz ker G daje n·∇q=0); minimalna kvadratna brzina preko svih translacijskih brzina je D=||q_t||²−bᵀG†b≥0. J_intr=F″−D=〈q,q_tt〉+bᵀG†b. Oba su neovisna o c; pseudoinverz nije obavezna, D se može definirati infimumom, uključujući nulto polje i degenerirani G. Budući da ∇q⊥q, radijalna komponenta nije izbrisana. Na F>0, D≥F′²/(2F); D−F′²/(2F) čisti je ostatak brzine promjene oblika nakon translacije i radijalne promjene. Na stacionarnim točkama radijalni član nestaje. Nema dijeljenja pri F=0.

Jedan zajednički c može se optimirati za cijeli visok C ili skup ortogonalnih pojaseva uz zbrojeni b,G; zasebni pojasni minimumi ne predstavljaju jednu zajedničku fizičku translaciju. Ovo je dijagnostika, ne uvedena energetska rezerva.

## 2. Egzaktan fizički kontratest znaka trzaja

Periodički legalan puni NS profil (ν>0, k cijeli):
 u=(A e^{-νk²t} cos(k(y−Vt)), V, 0), p=const.
 Konvekcija je V ∂_y u, a puna viskoznost točno daje eksponencijalni pad. Rez 0<K<k odstranjuje srednji V. F=A²e^{-2νk²t}/4 u normalizaciji prostornim srednjakom. Uz q=visoki profil:
 ||q_t||²/||q||²=ν²k⁴+V²k²,
 〈q,q_tt〉/||q||²=ν²k⁴−V²k²,
 F″/||q||²=2ν²k⁴.
 Za ν=.03,k=4,V=1, vrijednosti su 16.2304, −15.7696, 0.4608. Za V=0 prvi i drugi su oba +.2304, ista zakrivljenost. Sve vrijedi cijelo vrijeme, F strogo pada, nema jojo obrata. 2112 integer algebra konzistencija provjerenih preko k,ν=1..8,V=−16..16. V ovdje nije dozvoljena konstanta na R³ u L²; §1 ipak vrijedi za pokretne koordinate istog R³ polja, bez promjene dopuštenog početnog stanja.

OPOVRGNUTO: negativan Eulerov jerk pairing sam po sebi dokazuje fizičko samokočenje. Njegova vrijednost se može promijeniti proizvoljno translacijom; ukupna zakrivljenost i stvarni vremenski lag iz izvornog PDF ostaju egzaktni. Potreban je audit D,J_intr na stvarnim poljima. Nemamo raw polja iz PDF-a, pa njihove brojeve ne preinačujemo.

## 3. Nova kumulativna ograda jojo regeneracije po stvarnoj termalnoj dobi

N=−Π((u·∇)u), e=||Λ^{-3/2}N||₂. Na R³, uz standardni HLS/Sobolev:
 e≤c||u⊗u||_{3/2}≤c||u||₃²≤c||u||₂||∇u||₂.
 (Λ^{-3/2}∂Π je Riesz/Λ^{-1/2} operator.) Zato B(T)=∫₀ᵀ e²≤c U₀∫Z≤c U₀²/(2ν), s U=||u||²,Z=||∇u||². Obična energija, ne D₃. Na torusu analog za nenulte modove, uz odgovarajuću normalizaciju.

Na disjunktnom dyadičkom prstenu A_K={K≤|k|<2K}, K>0, neka r(t)=||P_A u(t)||₂, F_A=r²/2, C_A=∫_A |k||û|². Za bilo koji stvarni par valley a / kasniji peak b, h=b−a>0, bez zahtjeva stacionarnosti, puni NS daje mod-po-mod:
 û(b)−e^{-ν|k|²h}û(a)=∫_a^b e^{-ν|k|²(b−s)} Nhat(s)ds.
 Cauchy po vremenu s težinom |k|^{-3}, integral toplinskog kvadrata je |k|(1−e^{-2ν|k|²h})/(2ν). Slijedi točna donja ograda:
 B_{A,[a,b]}=∫_a^b∫_A |k|^{-3}|Nhat|² ≥
 ∫_A [2ν/(|k|(1−e^{-2ν|k|²h}))] |û(b)−e^{-ν|k|²h}û(a)|².
 Bez pretpostavke N slobodno upravljive sile. Jednakost u Cauchy nije automatski ostvariva stvarnim NS.

Definiraj d=(r(b)−e^{-νK²h}r(a))_+. Tada reverzna trokutasta i 1−e^{-x}≤min(1,x) daju zajedno
 B_{A,[a,b]} ≥ max{ν/K, 1/(8K³h)} d².
 Jača točka ν/[K(1−e^{-8νK²h})] također vrijedi. Koristi se max, ne zbroj dvaju donjih ograda za isti rad.

Ako je F_A(b)≥2F_A(a), d²≥(1−1/√2)²r(b)²≥β C_A(b)/(2K), β=(1−1/√2)²=.0857864376.
 Dakle
 B_{A,[a,b]} ≥ β C_A(b) max{ν/(2K²), 1/(16K⁴h)}.

Za bilo koju izabranu kolekciju svih tih obnova istoga fluida, vremena moraju biti disjunktna UNUTAR istog prstena (dodir krajeva dozvoljen). Različiti disjunktni prsteni smiju imati potpuno preklopljene vremenske prozore, jer B se egzaktno aditivno rastavlja po Fourieru.
 **Σ_{(K,I)} β C_A(b) max{ν/(2K²),1/(16K⁴h)} ≤ B(T)≤c U₀²/(2ν).**
 Nema brojanja istog donorskog budžeta dvaput; ne zbrajati sve ugniježđene visokofrekvencijske repove kao neovisne pojaseve. U pola intervala oba kraja pripadaju jednoj stvarnoj putanji, bez restartanja iz idealnoga polja.

## 4. Šta time stvarno dobivamo

DOKAZANO: konačan broj udvostručenih obnova na bilo kojem fiksnom prstenu iznad pozitivnog praga C_A(b)≥m0; i na svim prstenima s K≤Kmax odjednom. Granica je 2 Kmax² B/(βνm0). Za svaku izabranu beskonačnu kolekciju takvih obnova, K mora otići prema sve višim frekvencijama (osim konačno mnogo iznimaka pri svakom Kmax), a dvije ponderirane serije iz §3 moraju konvergirati. Isto vrijedi za stvarne kratke, ne nužno stacionarne intervale rasta. Nijedna minimalna konačna geometrijska skala nije nametnuta.

OTVORENO: puna kritična C povijest ne mora imati udvostručenje svakog pojedinog prstena. Ponderi ovdje su subkritični: čak C_A(b)~m i K~m mogu zadovoljiti termalnu cijenu ~1/m. Zato ovo samo isključuje fiksno-skalarno ili dovoljno skupo ponavljanje, ne beskonačni odlazak prema sve manjim skalama. Ne tvrditi da B već plaća svježu geometrijsku kompresiju. Na istim NEMESIS poljima izmjeriti D,J_intr, te na disjunktnim prstenima stvarne d, vrijednost toplinskog minimuma i stvarni B. Sljedeća meta je dokazati dodatnu NUŽNU razliku između stvarne cijene i termalnog minimuma pri obnavljanju sve viših prstenova, iz cijelog N(u) i stvarnog tlaka. Bez nove rezerve; bez pretpostavke da se svaki rast mora prelomiti. GLOBAL REGULARITY — OPEN.
