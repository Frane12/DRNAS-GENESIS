# Analitička simulacija obrata punog troosnog tenzora: križni prag, trzaj i kumulativni odgovor

2027-01-01. Nastavak CORE/NEMESIS 5f9853653da811f7cbc6900634950562a7d46046 i korisničke slike iz 4088b62a. Puna neforsirana 3DNS, isti tlak, sve tri komponente, uključujući off-diagonale. GLOBAL REGULARITY OPEN; ¾D₃ netaknuto. Matematičke identitete vrijede na glatkim prefiksima, numerika na punom periodičkom Fourier–Galerkin polju, ne dokaz R³.

## 1. Objektivni zajednički uvjet, umjesto triju dijagonalnih testova

A=∇u, S=sym A, ω=curl u, m=|ω|², P=ω·Sω, q=tr(A²), H=∇²p, −Δp=q.
𝓕=P sym(ω⊗Sω)+(2/9)q² ω⊗ω. M=∫𝓕 (u numerici prostorni prosjek), B=M', J=M''. Za bilo koji fiksni jedinični smjer n, promjena je nᵀM n, brzina nᵀBn, trzaj nᵀJn; ekstremi su svojstvene vrijednosti simetričnih matrica, ne tri izdvojene komponente.
B≼0 iff λmax(B)≤0 (trenutak u kojem ni jedan smjer ne raste). M(t)−M(a)≼0 iff ni jedan fiksni smjer nema kumulativni višak u odnosu na a. To su različiti događaji.

Ako su sve dijagonale B_ii<0, D=diag(−B_ii)>0, C=D^(−1/2)(B+D)D^(−1/2), nulta dijagonala C. Tada B=D^(1/2)(C−I)D^(1/2); B≼0 iff C≼I. Eksplicitno, sa c12=a,c13=b,c23=c, nužno i dovoljno:
1−a²≥0, 1−b²≥0, 1−c²≥0, 1−a²−b²−c²−2abc≥0.
Prva tri su parne kontrole, posljednja je zajednički troosni uvjet. Ako dijagonala nula, PSD zahtijeva nulu svih pripadnih križnih članova; puni svojstveni test uvijek vrijedi i na degeneraciji. Sam pad dijagonala znači tek da tri izabrane osi padaju. Niti parne kontrole općenito nisu dovoljne: C s a=b=c=3/4 prolazi sve parne, ali λmax(C)=3/2>1. To je algebarski primjer, ne tvrdnja da su ti brojevi baš realizirani NS poljem.

## 2. Egzaktni prvi i drugi vremenski izvod iz iste 3DNS

Neka L=−Δ i Π Leray. u1=u_t=Π(u×ω)−νLu; u2=u_tt=Π(u1×ω+u×curl u1)−νLu1. A1=∇u1, A2=∇u2. Nije konačna razlika opaženih F; puni operator s tlakom (Π), istom viskoznošću i svim triadama. 
B=∫D𝓕(A)[A1], J=∫(D²𝓕[A1,A1]+D𝓕[A2]).
Odvojeno, za materijalni gradient (D_t A=-A²-H+νΔA), globalna advekcija integrira se na nulu. Definiramo B_k=∫D𝓕[G_k] s G_g=−A², G_p=−H, G_v=νΔA; u Galerkinu još G_e=∇e s e=u_t+(u·∇)u+∇p−νΔu. B=ΣB_k. Drugi izvod:
J_k=∫(D²𝓕[A1,G_k]+D𝓕[∂t G_k]),
∂t G_g=−(A1 A+A A1), ∂t G_p=−H_t, −Δp_t=2tr(A A1), ∂t G_v=νΔA1. Projekcijski ostatak se također diferencira, nikad se ne tretira kao fizikalni izvor. J=ΣJ_k. U kodu drugi izvod dva neovisna računa: točni polinom Taylorovih jetova (A,A1,A2/2) i diferenciranje svakog punog fizičkog člana. Kvadratura Q>7K integrira prostorne polinome bez aliasinga (floating roundoff ostaje).

Za jednostavnu vršnu svojstvenu vrijednost b=λmax(B) i njezin v, b'=vᵀJv=ΣvᵀJ_kv. Ako promjena smjera nije zanemariva, b''=vᵀM'''v+2Σ_{i<3}|v_iᵀJv|²/(b−b_i). Drugi član nije zasebna fizička energija; pokazuje učinak promjene najpovoljnijega smjera. Ne koristimo inverzni jaz kao globalnu ogradu: kod sudara vlastitih vrijednosti radimo izravno s matričnim omotačem.

## 3. Analitički simulator, bez poznavanja buduće putanje

Iz sadašnjeg stanja t0 računamo B0,J0 i K0=M(t0)−M(a). Za h≥0,
B(t0+h)=B0+hJ0+E_B(h),
M(t0+h)−M(a)=K0+hB0+(h²/2)J0+E_M(h).
Ako na promatranom glatkom intervalu imamo M3≥sup||M'''||op, onda ||E_B||op≤M3 h²/2, ||E_M||op≤M3 h³/6. Weyl daje dvosmjerne rigorozne omotače λmax srednjih matrica ± tih ostataka. Negativna gornja ograda znači da nijedan smjer ne raste / nema višak; pozitivna donja da postoji rast / višak. Ovo je točan intervalni kriterij kada je M3 certificirana. Bez certificiranog M3 korijeni λmax matričnih polinoma su prognoza, ne dokaz. 
M3 se može ograditi iz istog punog operatora: u3=Π(u2×ω+2u1×curl u1+u×curl u2)−νLu2; A3=∇u3. C0=40/9, C1poly=6C0, C2poly=30C0, C3poly=120C0 iz multilinearnosti stupnja šest. ||M'''||op ≤ ∫[C3poly |A|³|A1|³+3C2poly |A|⁴|A1||A2|+C1poly |A|⁵|A3|]. Potreban je intervalni supremum, ne samo uzorkovane točke. Kod radi prospectivni Taylorov model na t0 i uspoređuje kasnije integriranom putanjom, bez upotrebe budućeg polja u predikciji. Duga prognoza može pogriješiti; to se izričito prijavljuje.

## 4. Prijenos na CORE-ov prirodni lokalni volumen

Na I_j držimo ℓ_j,λ_j fiksnima i x'(t)=mean_{B2ℓ_j(x)} u. χ≥0 radijalni test, =1 Bℓ, supp B2ℓ; W_j=χ/ℓ_j³. Lokalni tenzor M_j^loc=∫W_j Φ_{λ_j}(A). 
Egzaktno `dM_j^loc/dt=ℓ_j^-3[∫χ 𝓡_λ + ∫Φ (u−x′)·∇χ +ν∫Φ Δχ]`. Zato sada PSD uvjet djeluje na stvarni lokalni odziv s transportom i difuzijskim rubovima, ne samo na izolirani izvor. Za Φ vrijedi ||Φ||≤c0 min(|A|/λ,|A|²/λ²), jer x^6/(1+x²)^3≤x i ≤x². Poincaré kao u CORE dokazu daje transportnu normu ≤ C/λ ∫_{B2ℓ}|A|²; difuzijska norma ≤Cν/(λ²ℓ²)∫|A|² = C/λ ∫|A|². S prethodnom lokalnom entropijskom ogradom:
∫_{I_j}||dM_j^loc/dt|| ≤ C[C_j(t_j)/R_j+(R_j/ν³)∫_{I_j}C_j(t)dt+L⁻³X_j],
C_j(t)=∫_{B4Lℓ_j(x(t))}|A|². Dakle ista ograda sada plaća i stvarnu promjenu lokalne opservable (s protokom kroz rub), ne samo lančanu reakciju. Sve tri osi, puni tlak, bez ¾D₃.
Na skoku rekorda razlika je egzaktno ∫W_{j+1}(Φ_{λ_{j+1}}−Φ_{λ_j})+∫(W_{j+1}−W_j)Φ_{λ_j}. Smjena centra/radijusa opservable nije fizički izvor. Frobeniusova norma skoka ≤ ||M_{j+1}(t_{j+1})||+||M_j(t_{j+1})|| ≤C puta zbroj lokalnih koncentracijskih udjela dviju kugli, jer λ²ℓ³=2R.
U grani A, sup X_j<∞, izbor L_j=(1+j)^((1+δ)/3), L_j≥2, plaća Σ L_j^-3 X_j. Ako η_j=sup_{t∈I_j,x}∫_{B4L_jℓ_j(x)}|A|²/R_j ima Σ η_j<∞, onda je Σ cijela lokalna varijacija i svi skokovi konačni (centriranje proizvoljno među lokalnim mean-drift jezgrama). Ako η_j samo →0 za svaki fiksni L, po rekordima nestaju akcija i skok, ne nužno njihov zbroj. To je precizna uvjetna ograda prirodnog volumena; enstrofijska koncentracija može još opstati i nije dokazano da singularni niz mora imati divergentnu akciju ovog tenzora. Dodatni faktor ostaje otvoren za opću klasu.

## 5. Puni numerički rezultat
 
### Controls, exact same irregular initial field
ν=.02, peak0=5, T=1.92. N32 dt=.004 sample .06 Q72; N32 dt=.002 sample .03 Q72; N48 dt=.004 sample .06 Q108. Exact same Fourier initial field projected to each resolution, no change of dynamical equation. Separate Jparts replay N32 half dt (5 snapshots) and N48 (4 snapshots) through .96. Spatial polynomial closure maximum 5.80e−13 / 5.63e−13 / 1.65e−12. Simpson endpoint defect 7.84e−6 / 4.86e−7 / 7.83e−6. Maximum independent Jparts chain closure N32≤1.20e−12, N48≤3.03e−12. Raw full nine-component matrices, not only eigenvalue statistics, attached in JSON.GZ.
 
| kontrola | sve koordinatne osi prestanu rasti | svi prostorni smjerovi, rate | parni test | kumulativni svi smjerovi |
|---|---:|---:|---:|---:|
| N32 dt=.004 | .471432 | .964083 | .964022 | 1.648121 |
| N32 dt=.002 | .471205 | .964098 | .964040 | 1.647726 |
| N48 dt=.004 | .465749 | .938509 | .937998 | 1.623423 |
 
Ovo su interpolacije između stvarnih uzoraka (ne intervalni certifikati); za matrične testove interpolira se cijela simetrična matrica pa traži λmax=0. Značajna prostorna razlika 0.0256 potvrđuje potrebu kontrole; vremenska N32 razlika 1.52e−5 za rate i 3.95e−4 za kumulativni povrat. Prolaz parnih uvjeta prethodi punom uvjetu na N48 za oko .000511 (interpolacija, nije zasebno certificirani kratki interval). Na N48 korisnička slika s obratima približno .94 i 1.62 reproducirana neovisno.
 
N48 t=.48: B dijagonale [−.05131729,−.14769524,−.72826854], eigen [−.92058062,−.27671776,+.27001730]. Najaktivniji smjer (predznak proizvoljan) (0.66040,−0.70170,0.26737). Trijada križnih normiranih c=[−3.40142,.08550,−1.11240], det(I−C)=−12.46145. t=.90: c=[−.09228535,.08392421,−1.12066943], det=−.28881894, λmax(B)=+.0084554293; t=.96: c=[.09213696,.08572151,−.93235982], det=+.12959555, λmax(B)=−.0043203001. Na svim kasnim uzorcima do 1.92 B≺0; ne tvrdi se nužno zauvijek niti između uzoraka. Najaktivniji smjer se rotira od dominantnog x−y prema y−z. Dvije parne osi mogu izgubiti kapacitet dok treća križna ostaje.
 
### Prospektivna simulacija (izvod iz tadašnjeg polja, ne fit unaprijed dostupnih točaka)
 
| polje | t0 | predviđeni događaj | neovisni replay, interpolacija |
|---|---:|---:|---:|
| N32 half | .90 | .96692682 | .96409790 |
| N48 | .84 | .94759576 | .93850946 |
| N48 | .90 | .93934221 | .93850946 |
| N48, kumulativni | 1.20 | 1.57842476 | 1.62342278 |
| N48, kumulativni | 1.44 | 1.62085782 | 1.62342278 |
| N48, kumulativni | 1.56 | 1.62327217 | 1.62342278 |
 
N48 t0=.90 zamrznuti najjači smjer daje .93696041, puni matrični model .93934221; potonji je bliži stvarnoj procjeni .93850946. Dugoročna kvadratna prognoza t0=.72 daje 1.36946 umjesto 1.62342, namjerno prikazujemo i neuspješnu daleku prognozu. Brojevi isključivo finite-DNS numerički predictor, ne rigorozno enclosure bez M3. 
N48 potpisani trenutni vᵀB_kv na .90: geometrija +.377553915, tlak −.122958526, viskoznost −.246140669, projekcija +.000000709. Puni saldo +.008455429. Na .96 geometrija +.336039727, tlak −.107148551, viskoznost −.233209895, projekcija −.000001581, ukupno −.004320300. Tlak i viskoznost pojedinačno imaju manji negativni rad na kasnijem uzorku, ali geometrijska proizvodnja još više oslabi. 
N48 **trzaj** vᵀJ_kv (trenutačni v fiksiran pri kontrakciji, nije zasebno deriviranje rotirajućih pojedinih izvora): 
- .48: geometry −1.164920607, pressure +.150627460, visc −.839236623, e +.000979311, total −1.852550460;
- .72: −.099881848, −.009920769, −.276239418, +.000301714, total −.385740320;
- .90: −.127014184, +.032491722, −.134727770, +.000480342, total −.228769890;
- .96: −.143720811, +.042148069, −.096689321, +.000572400, total −.197689662.
Na .90 tlak je kočnica, ali trenutačni tlačni trzaj pozitivan (kočnica popušta u tom fiksnom smjeru); geometrijski i viskozni trzaj negativni. N32 half .90 isti znaci [−.142986706,+.042606642,−.164885146,+.019584857]; .72 pressure znak N32 pozitivan dok N48 negativan, stoga .72 pojedini tlačni trzaj prostorno REFINE. Pri .90 N48 spektralni član ponovnog izbora smjera 0.70099457, ugaona brzina 0.68097161 (iz math J, nije novi energijski izvor). 
Dodatno, za svaki pojedini rotirajući smjer doprinos ima egzaktno d(vᵀB_kv)/dt=vᵀJ_kv+2v′ᵀB_kv. Zbroj svih drugog dijela je 2v′ᵀBv=2b v′ᵀv=0; nije dodatna proizvodnja. N48 .90 rotacijski transferi [−.636848060,+.262187324,+.375217939,−.000557203], ukupno −3.95e−14. Na .48 [−8.918738519,+4.464144282,+4.455478385,−.000884147], ukupno 4.59e−12. Time se objašnjava kako se pojedini negativni radovi mogu ublažiti u rotirajućem smjeru čak dok fiksirani viskozni trzaj koči. FIZIKA FIRST: ne postoji jedna monotona tlačna kočnica. Obrat nastaje zajedničkim promjenama deformacije, viskoznosti i tlaka, te rotacijom stvarnog smjera. CORE lokalni rezultat iz §4 daje konkretnu uvjetnu putanju prema prirodnom volumenu; sumabilnost koncentracije za sve dopuštene početne podatke, kao i globalna regularnost, ostaju otvorene. ¾D₃ netaknuto.
 
### Reprodukcija
```
python directional_jet.py --N 32 --dt .004 --sample .06 --out n32.json
python directional_jet.py --N 32 --dt .002 --sample .03 --out n32half.json
python directional_jet.py --N 48 --dt .004 --sample .06 --out n48.json
python directional_jet.py --N 32 --dt .002 --T .96 --jetparts --times .48 .72 .84 .90 .96 --out n32jparts.json
python directional_jet.py --N 48 --dt .004 --T .96 --jetparts --times .48 .72 .90 .96 --out n48jparts.json
python analyze_directional.py n32.json n32half.json n48.json > summary.json
```

## 6. Korisnički novi kontratest omjera F/enstrofija (iz dostavljene slike, ne naš replay)
Za prave rekorde R_j, definiraj C_j=(M(t_{j+1})−M(t_j))/R_j. Tada kumulativni matrični omjer od početka do n je ̄C_n=Σ_{j=0}^{n−1}2^j C_j/(2^n−1). To je točan **matrični** težinski prosjek; λmax(̄C_n)≤Σ weights λmax(C_j), ne jednakost općenito. Donja ograda λmax(̄C_n)≥w_last λmax(C_last)+(1−w_last)λmin(̄C_{n−1}), a stvarni fiksni receiver zahtijeva isti v za sve C_j. Zadnji rekord nosi otprilike pola težine. Slika J4 (ν=10⁻⁵, navedena mreža 32×216×36) prikazuje 8 rekorda, 72.98→64.37 per-record i 67.66 kumulativno; jača sprega (40×216×40) 5 rekorda, per-record 134.52→448.09, kumulativno 294.85. Fiksni smjer (1,−4,2)/√21 prvog B: dijagonala +41.37, miješani −69.12, zajednički −27.75. To ruši pretpostavku da prikazani rekordni omjer uvijek pada u svim konfiguracijama; stvarna prostorno/vremenska kontrola tih dvaju polja nije neovisno provedena u ovome radu. 
Na R³ pod NS skaliranjem u_b=b u(bx,b²t), ν isti, M_b=b⁹M,Z_b=bZ, pa sirovi omjer ΔM/ΔZ skale b⁸. Prirodni bezdimenzionalni kandidat za stvarne prostorne integrale je ν¹²ΔM/R_j⁹, tj. ν¹² C_j/R_j⁸, ne nepromjenjiv sirovi omjer. Ni taj normalizirani omjer nije ovdje dokazano monoton. Za srednje integrale na periodičkim domenama moraju se eksplicitno pratiti stvarni volumeni. 
