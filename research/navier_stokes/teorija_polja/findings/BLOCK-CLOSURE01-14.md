# BLOCK-CLOSURE01–14 — lifetime, obnova i prijenos energije

13.12.2026. Istraživačka sinteza. Bez automatskog prijema u dokazni ledger; globalna regularnost R³ OPEN. Izvorne skripte i zapisi 01–13 sačuvani neizmijenjeni, potvrđeni Git blob hashom prema lokalnim izvornicima. Nije nova PDF revizija.

## Zajednička egzaktna osnova
Za glatko nestlačivo neforsirano rješenje, F_K=||P_{>=K}u||²/2, J_K=−<P_{>=K}u,(u·∇)u>, D_K=||∇P_{>=K}u||². F'_K=J_K−νD_K; e_K=F_K−F_{2K}, e'_K=J_K−J_{2K}−ν(D_K−D_{2K}). Unutarnji tokovi u lancu poništavaju se. J je potpisan. Pojasevi nisu materijalne cijevi; rad tlaka i rubna viskozna razmjena za materijalni volumen ostaju zasebni.
Zbroj dyadičkih repova Σ K²∫F_K≤2E0/(3ν) slijedi iz Σ_{K<=|ξ|}K²≤4|ξ|²/3 i energetske jednakosti. Ne zabranjuje kritične cikluse trajanja O(K^-2) na beskonačno mnogo skala.
Za zatvoreni pragovni ciklus e_K(s)=e_K(t) vrijedi I=O+V, gdje su ulaz i izlaz integrali odgovarajućih pozitivnih/negativnih dijelova rubnih tokova. Ako e≥e*, τ≤(I−O)/(2νK²e*). Post-peak rep može napajati sljedeći pojas. Bez pozitivnog J, F_K(t)≤F_K(s)exp(−2νK²(t−s)). Razlaganje s J+ i J− daje efektivnu stopu gubitka (J−+νD)/F≥2νK²; stara zaliha nakon jednog viskoznog vremena ≤e^-2 početne zalihe (udio u završnom vrhuncu ≤e^-2 samo ako F(s)≤F(t)). Nije fizičko označavanje energije.

## Sažetak modula i negativne kontrole
01: četiri člana prijenosa, protuprimjer univerzalnoj kontrakciji svake skale; 02: posebna posmična klasa, privremeno višeskalno pojačavanje, ne pobija asimptotsku tvrdnju za pojedino rješenje.
03–05: potpisana bilanca, prijenos naprijed/natrag, zajednički disipacijski budžet i uvjetne ograde obnove; ne izvode univerzalni minimalni lifetime u kritičnom skaliranju. 05 raniji R³ koeficijenti nisu ovdje neovisno ponovno certificirani.
06–08: prag 50% vršne energije, preklapanje, ostatak nakon ciklusa, mogući obrnuti redoslijed vrhunaca; pragovno definirani pojasevi, ne Lagrangeovi paketi. 09: memorija i novi dotok; kriterij pozitivnog napajanja uvjetan. 10: izravni izvor G_K i geometrijski rad. 11: primjer G_K=0, J_K−νD_K=0.255, λ_K=−0.34 na torusu pri ν=.02, K=4; trenutačno pozitivno prigušenje nije univerzalno. 12–13: kumulativna geometrija, odvojene disipacije i asimptotski slabljenje dovoljno udaljenih modova tijekom viskoznog prozora. Numerički rezultati periodički, ne intervalni; mnoge mreže nisu konvergirane, 12 jedna završena simulacija. Niski algebarski rezidual nije procjena pogreške PDE. Izvodi i arhive 01–13 nisu svi neovisno ponovno auditirani u ovom commit-u.

## 14: uski rubni kanal udaljenog izravnog napajanja
Na R³ ili torusu, neka 0<Q≤K/2, a=P_{<Q}u, b=P_{[Q,K)}u, z=P_{[K−Q,K)}u, h=P_{>=K}u. P je Lerayeva projekcija. Fourierov nosač proizvoda daje P_{>=K}P(a·∇a)=0 i P_{>=K}P(a·∇(b−z))=P_{>=K}P((b−z)·∇a)=0. Zato je egzaktno
g_K=−P_{>=K}P((a+b)·∇(a+b))=−P_{>=K}P(a·∇z+z·∇a+b·∇b).
Izravni doprinos udaljenog polja zahtijeva z; geometrijski rad a na već postojećem h nije isključen. G=||g_K||₂≤||a||∞||∇z||₂+||z||₂||∇a||∞,op+||b||∞||∇b||₂. Tlak obuhvaćen P.
Za X=||h||₂>0, X'=f+ (σ_a+σ_b−νD_K/X²)X, f=<h,g_K>/X, σ_w=−<h,S_w h>/X². Točna bilanca uključuje nelinearnu razmjenu, bez pretpostavke pozitivnosti.
Na R³ s fizičkim normama, ||S_a||∞,op≤sqrt(Q³/(45π²))||∇a||₂: za jedinični e kutni prosjek (n·e)²(1−(n·e)²)=2/15, radijalna integracija Q³/3, unitarni Fourier. Na τ=1/(νK²), ∫|σ_a|≤sqrt(Q³ E0/(45π²ν²K²)); Q=sqrt(K0 K) za K≥4K0 daje O(K^-1/4) i sužava relativnu širinu z na Q/K. Ne dokazuje mali ||z||₂, mali σ_b niti mali G.
Uvjetni lifetime most: ako za sve prozore duljine ≤τ vrijedi ∫(σ_a+σ_b)_+≤C<1 jednoliko za velike K i R_K=sup_t sqrt(K)/ν ∫_{max(0,t−τ)}^t G(s)ds, D_K/X²≥K² daje kernel ≤exp(C−νK²(t−s)). Pun prozor daje kontrakciju exp(C−1), skraćen početni prozor gornju ogradu exp(C)X(0)+exp(C)∫G. Stoga limsup_{dyadic K→∞} sup_t sqrt(K)X(t)/ν ≤ exp(C) limsup R_K/(1−exp(C−1)) za H¹ početne podatke, uz navedene uniformne hipoteze. Ispod sqrt(2·97.0637551944) kriterij TAIL-GATE07 zatvara nastavak. Nije dokazana nijedna univerzalna hipoteza ovog mosta. Pozitivni integral može se ograničiti odvojenim budžetima a,b, ali kritični bliski budžet ostaje otvoren.

## 14: numerička provjera
Tri nove pune periodičke Fourier–Galerkin RK4 integracije, strogi 2/3 rez, ν=.02, T=.4, E0=2.5, seed 17; mreže 16³, 24³, dt .02 i .01. 76 uzorkovanih kombinacija vremena, K=2,4 i Q=K/3,K/2. Max ||P_high P(a·∇a)||₂=3.431e−17; max rezidual dekompozicije g=8.482e−16; max rezidual J=1.083e−15. Nisu ista početna polja preko mreža (random generiranje na svakoj mreži); nema prostorne konvergencije ni intervalne certifikacije. Nema testa punih viskoznih prozora, stvarnih materijalnih cijevi, niti univerzalne kontrakcije. Sažetak i izvršiva skripta u evidence. Izvorni puni 14 JSON dostupan u lokalnoj arhivi razgovora, SHA256 48aea6072255027de2056255f37d7ff2dd90594107c0e05bd8e4e3f663c33280; nije uključen u ovaj commit, može se regenerirati skriptom (floating-point platform dependence).

## Sljedeća obveza
Kontrola energije uskog rubnog kanala z i bliskog deformacijskog budžeta na kliznim viskoznim prozorima; stresirati s već napunjenim repom, niskom ν i identičnim početnim Fourierovim koeficijentima na različitim mrežama. Odvojiti egzaktne izvode, periodičke podatke i R³ nastavak.
