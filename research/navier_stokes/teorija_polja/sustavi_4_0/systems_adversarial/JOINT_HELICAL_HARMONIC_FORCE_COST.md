# DRNAS — zajednička helicalna harmonijska cijena stvarne visoke sile

30.12.2026. **GLOBAL REGULARITY — OPEN.** Nastavlja COMPARABLE_QUARTIC_GEOMETRIC_CRITICAL_GATE i W_HELICITY_OPTIMAL_FORCE_DISPERSION. Direktno kontroliramo kumulativni C rast iz pune N sile, bez deriviranja F ili uvođenja novih energetskih rezervi. R³, ν>0, bez vanjske sile, ¾D₃ netaknuto. Ova alternativa obuhvaća i usporedive kvarte, i međusektor, ali nije univerzalna gornja ograda.

## 1. Dvije stvarne chiralne sile moraju zajedno hraniti C

N=−Π div(u⊗u); u_s=P_s u, N_s=P_s N, C_s=||Λ^(1/2)u_s||², M_{3,s}=||Λ^(3/2)u_s||². Iz nelinearne helicitetne neutralnosti 〈curl u,N〉=0 slijedi
    p=〈Λu_+,N_+〉=〈Λu_-,N_-〉,
    C′=4p−2νM₃, M₃=M_{3,+}+M_{3,-}.
p stvarni potpis, nikad se ne zamjenjuje nezavisnim maksimumima dviju chiralnosti.

Za proizvoljan trenutni radijalni cutoff R≥0, p_s^hi=〈ΛP_{>R}u_s,P_{>R}N_s〉, D_s=||Λ^(3/2)P_{>R}u_s||². Niski dio p−p_s^hi iz dualnosti:
    |p−p_s^hi|≤||Λ^(5/2)P_{≤R}u_s|| ||Λ^(-3/2)N_s||
               ≤ R^(3/2)√Z e(t)=L_R(t),
gdje e(t)=||Λ^-3/2 N||. Na fiksnom R ∫L_R≤R^(3/2) √(∫Z ∫e²), konačno iz obične energije i već dokazane negativne norme sile. Ako R(t) varira, ovo je i dalje trenutni rez rada, nema derivacije maske.  

Definiraj za svaki znak STVARNU poravnanost visokog N prema brzini:
    A_s(t,R) = [(p_s^hi)_+]²/D_s      ako D_s>0, inače 0.
Cauchy daje A_s≤F_s², F_s=||Λ^(-1/2)P_{>R}N_s||. Nulta pohrana znači nulti potpis, pa nema dijeljenja nulom. A_s uključuje pozitivni dio samo kao potrebni uvjet za ukupni rast; stvarni negativni p ostaje u C bilanci. Ako p>L_R, oba p_s^hi>0, stoga
    (p−L_R)_+ ≤ √(D_s A_s) za OBA s.
Kombiniraj OBA istodobno (ne zbrajaj dvije nevezane energije). Neka
    H_R = A_+ A_-/(A_++A_-) kada nazivnik>0, inače 0.
To je pola harmonijske sredine kvadrata stvarne poravnate sile. Iz dvije nejednakosti:
    (p−L_R)_+² ≤ (D_++D_-) H_R ≤ M₃ H_R.
Za A_s=0 jedan uvjet daje (p−L_R)_+=0, pa ista formula vrijedi bez dijeljenja. Ako izostavimo stvarnu faznu poravnanost i uzmemo A_s=F_s² dobivamo slabiju normnu ogradu, ne novu rezervu.

## 2. Cijeli vremenski saldo, dvije korisne ograde

Iz jedne C bilance:
    C′ ≤ 4L_R + 4√(M₃ H_R)−2νM₃.
Maksimizacijom po √M₃≥0, odnosno ostavljanjem dijela postojećeg kočenja:
    C′ ≤ 4L_R +(2/ν) H_R,
    **C′+ν M₃ ≤ 4L_R +(4/ν) H_R.**
Druga slijedi 4√(M₃ H_R)≤ν M₃+4H_R/ν. To su dvije alternative ISTE C bilance, ne zbrajati. Zato za bilo koji fiksni R konačnost ∫H_R na kasnom glatkom prefiksu dokazuje C bounded→ESS nastavak. To može vrijediti čak kad su oba odvojena ∫F_s² beskonačna kroz različita vremena (H_R kontrolira njihovu istodobnu, stvarno poravnatu akciju). Ovo je rigorozni SAFE predikat za cijelu opisanu podklasu, ne univerzalna tvrdnja o N.

Ako se R(t) bira adaptivno, uvjet je ∫L_R<∞ i ∫H_R<∞. Primjeri dovoljnih uvjeta za H_R: istodobna slaba poravnanost jedne chiralnosti, ili konačan ∫F_+ F_- (jer H≤F_+ F_-/2), ili eksplicitna frekvencijska ograda iz §3. Čisto helicalni početak nije automatski cijela takva povijest; druga chiralnost može se poslije aktivirati (prethodni egzaktni kontratest).

## 3. Nužna dvostruka frekvencijska regeneracija sile na svakom velikom rekordu

Za stvarni potpuni C-udvostručujući I_j=[a_j,b_j], C(a_j)=m_j,C(b_j)=2m_j i m_j≤C≤2m_j, definiraj stvarne cijene
    E_j=∫_{I_j} Z,  B_j=∫_{I_j} e².
Obje konačne i disjunktni zbrojevi omeđeni (obična energija). E_j>0, B_j>0 na rastućem rekordu jer bi N=0 a.e. pripisao C′≤0. Uz to B_j≤c_data E_j iz prethodnog pointwise ||Λ^-3/2N||²≤c UZ. Odaberi fiksni rez unutar rekorda
    R_j=[m_j/(8√(E_j B_j))]^(2/3).
Ovo je stvarna provjera završenog rekorda, ne prognoza iz budućih podataka. Cauchy daje 4∫_{I_j} L_R≤m_j/2. Zato iz jače §2:
    **∫_{I_j} H_{R_j} dt ≥ ν m_j/8+(ν²/4)∫_{I_j} M₃ dt.**
Nikada nije pretpostavljena ukupna konačnost M₃; ovo je DONJA potrebna cijena za singularni povratak. R_j→∞ i R_j/m_j^(2/3)→∞ jer E_j,B_j→0 na disjunktnoj hipotetskoj singularnoj povijesti. 

Još preciznije: neka b_s(t,R)=||Λ^-3/2 P_{>R}N_s||². Definiraj stvarni efektivni frekvencijski omjer poravnate sile
    k_{s,eff}²=A_s/b_s ako b_s>0, inače 0.
To je stvarni `F_s²/b_s` (drugi radijalni moment negativne norme sile) puta kvadrat pozitivne fazne poravnanosti s Λ^(3/2)u_s. Nijedna amplituda niti faza nije neovisno birana. Budući da
    H_R≤min(A_+,A_-)=min(k_{+,eff}² b_+, k_{-,eff}² b_-),
ako barem jedan k_eff²≤L², na tom rezu H_R≤L² e². Stoga za fiksni R, bounded min(k_{+,eff}²,k_{-,eff}²) na završnom glatkom prefiksu dokazuje SAFE iz ∫e², čak bez fiksne gornje frekvencije pojedine sile. 
Na rekordu uzmi `L_j²=ν m_j/(16B_j)` i T_j={t∈I_j: OBA k_{s,eff}²(t,R_j)>L_j²}. Izvan T_j, ∫ H≤ν m_j/16. Zato
    **∫_{T_j} H_{R_j} dt ≥ ν m_j/16+(ν²/4)∫_{I_j}M₃ dt.**
Dakle nije dovoljno da se visoki izvori naizmjence vrate. Na SVAKOM potpunom rastućem rekordu obje stvarne chiralne sile moraju istodobno imati visok efektivni radijalni/fazni odziv, s pragom L_j reda √(m_j/B_j)→∞. H_R>0 ovdje zahtijeva pozitivan visok potpis obiju chiralnosti, ne samo postojanje normi. Ne tvrdimo da je taj skup povezan ni da su oba C_s′ pozitivna (viskozni momenti mogu različito djelovati). 

## 4. Reproducibilni gate

[audit_joint_helical_harmonic_force.mjs](audit_joint_helical_harmonic_force.mjs) izvršen točnim racionalnim računom: PASS za 1.872 zajednička harmonijska slučaja (uključujući optimalnu težinu), 3.744 Young nejednakosti, 72 slučaja s nulom i 1.872 efektivna frekvencijska gatea. Nisu to 3DNS simulacije niti dokaz univerzalne konačnosti H_R.

## 5. Veza sa svježim F i W, što ovaj put stvarno jest rezultat

Ova ograda obuhvaća sve donor/receiver sektore koje prethodni F napad nije platio, jer dolazi iz pune sile N i stvarnog u, a ne aproksimacije izolirane četvorke. Ako je H_R kumulativno omeđen, time C nastavak zatvara cijelu povijest neovisno o eventualno pozitivnim lokalnim F fazama. Ne tvrdi se da je time zasebno omeđen svaki W kvartični integral; W bilanca i prethodni D_* ostaju druga provjerljiva alternativa, ne dodatna isplata. 
Obična energija daje konačan ∫e², ali ne i ∫H_R. Razlika je stvarni r² ponder i fazna poravnanost; i na prostorno skaliranim legalnim glatkim NS putanjama odgovarajuće neporavnate ||Λ^-1/2 N_s||²/||Λ^-3/2 N||² raste kao kvadrat skale kad su sile nenulte. Ne smije se iz neponderirane norme zaključiti univerzalno ograničenje ovog novog pondera.
OTVORENO: dokaz da puna dinamika stvarno onemogućuje beskonačno istodobno održavanje ovog poravnatog harmonijskog rada na sve višim frekvencijama, uz postojeće W, κ i potpisane povratke. Izveden je precizan novi nužni rekordni uvjet i cijela nova dovoljna podklasa. Nema novog 3DNS runa ni vanjskog neovisnog audita. ¾D₃ netaknuto.
