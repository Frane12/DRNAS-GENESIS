# PRIORITET — vremenski registar nužne regeneracije W i C

30.12.2026. **GLOBAL REGULARITY — OPEN.** Nastavlja CANONICAL_CLASS_SUBCLASS_REGISTRY, CORE_MILLER_TRIAD_RADIAL_AUDIT i CORE_VARIANCE_REGENERATION_AUDIT. Primarni smjer: klasifikacija svih legalnih početaka i njihovih stvarnih povijesti, iscrpne podklase, dokazi nasljeđivanjem. Bez dvostrukog rada, bez novih rezervi, ¾D₃ netaknuto. R³, ν>0, neforsirani puni NS.

## 1. Nova vremenska implikacija: omeđena W pohrana isključuje slom

U=||u||², Z=||∇u||², Q=UZ, C=||Λ^(1/2)u||², v=1−C²/Q, W=Cv. Nenulto R³ L² polje ima 0<v<1. Sve veličine iz istog u(t); nema novog skaliranja. Prethodna selektivna trijadna lema daje za svaki 0<δ<1 prag R=R(δ,ν) takav da
    Q>R, Q′>0  ⇒  Qv³ ≥ b,    b=Q_△(1−δ)/(1+δ)>0.
Koristimo samo taj prethodno izvedeni univerzalni uvjet, ne pretpostavljamo da je njegova kumulativna cijena konačna.

**Lema.** Na svakom stvarnom glatkom intervalu [a,T), ako W≤M<∞, onda je C omeđen do T. Eksplicitno uzmi
    L=max(1,C(a),2M,√R+1, 2M³/b+1).
Na svakom otvorenom povezanom dijelu gdje C>L vrijedi v=W/C<1/2, Q=C²/(1−v)<2C² i Q>R. Usto Qv³=(W³/C)/(1−v)<2M³/C<b, pa Q′≤0. Ulazni rub C=L (ili početni rub; C(a)≤L) ima Q≤2L². Unutar istog dijela stoga C²≤Q≤2L². Izvan dijela C≤L. Dakle sup C≤√2 L, za proizvoljan broj povrataka i bez pretpostavke monotonosti cijelog Q.
Sobolev Hdot^(1/2)→L³ i ESS kriterij iz prethodnog audita daju nastavak preko bilo kojeg konačnog T. Svaka cijela početna klasa čija pre-basin povijest zadovolji ovu ogradu je SAFE (ulazak u bazen ako se dogodi, inače nastavak i konačan energetski horizont). Terminalni vanjski rep s omeđenim W je UNSAT. To ne pretpostavlja konačnost nelinearne akcije.

## 2. Jači test po punim C udvostručenjima

Ako je C neomeđen na hipotetskom konačnom kraju T*, uzmi potpune stvarne C-udvostručenja [s_j,t_j] s C(s_j)=m_j, C(t_j)=2m_j i C≥m_j cijelim intervalom (zadnji prolaz m_j prije prvog 2m_j). m_j→∞. Izaberi m_j²>max(R,4b).
Ako v(s_j)≥1/2, već W(s_j)³/C(s_j)≥m_j²/8>b/2.
Inače Q(s_j)<2m_j²<4m_j²≤Q(t_j); postoji unutarnji presjek s Q′>0. Na njemu Q>R. Ako v≥1/2, opet W³/C≥m_j²/8>b/2. Ako v<1/2, prethodna lema daje
    W³/C=(1−v)Qv³≥b/2.
Prema tome na SVAKOM dovoljno velikom potpunom C-udvostručenju, uključujući stvarne međupadove Q, postoji t s
    W³/C ≥ b/2,  W ≥ (b m_j/2)^(1/3).
To je nužna regeneracija stvarne radijalne varijance, ne samo pozitivni sign i ne tvrdnja da isti presjek mora imati sva tri ranija pozitivna sektora. Podklasa s eventualnim W³/C<b/2 na svim dovoljno visokim C presjecima je SAFE (inače bi takvi rekordi postojali). Pravilo se nasljeđuje na sve podklase. Ne uvoditi dodatnu cijenu za već knjiženi WB.

## 3. Pet obveznih rekurentnih znakova — egzaktna sortirnica

Iz postojećih nužnih terminalnih obveza Q′>0, S_D>0, g_*>0 i prethodne leme slijedi da singularan rep mora imati arbitrarnо kasne presjeke s C′>0 i s W′>0. Razlog: ni C ni W ne smiju biti omeđeni na bilo kojem završnom prefiksu do T*, a njihova eventualna nepozitivna derivacija to onemogućuje. C′ i W′ su stvarni NS izvodi, ne novi nezavisni izvori. Dodatne dvije maksimalne UNSAT obitelji: nedostaje C′>0, nedostaje W′>0. Svaki njihov podskup se zatvara bez ponavljanja.

Koristimo točno 11466 postojećih nužno kompatibilnih outside proširenih oznaka (audit_kappa_W_class_refinement.mjs), projiciranih na 5 bitova: 1=peak, 2=kompresija, 4=Q, 8=C, 16=W pozitivan izvod. Sve 32 maske imaju formalne oznake. Recurrent mask set mora imati bitwise OR 31. Egzaktni skript audit_five_channel_liveness.mjs daje:
- 4294967296 formalnih skupova;
- 325262 UNSAT prema pet nužnih liveness obveza;
- 4294642034 još formalno kompatibilnih (ne stvarni NS witness);
- 462 inclusion-minimalnih obrazaca: 1 singleton, 90 parova, 305 trojki, 65 četvorki, 1 petorki.
Ovo je rafiniraniji prostor; broj se ne uspoređuje izravno s ranijih 256 skupova triju bitova. Račun inclusion-exclusion obuhvaća sve skupove bez enumeriranja 2^32; minimalna antichain je pomoć protiv dupliciranja obveza, ne zamjena stvarnih repova. Jedan uski singularni rep mora omogućiti sve ove reakcije; njihova učestalost i magnituda nisu iz Boolean modela.

## 4. Sljedeći čvor

Teret dokaza preostalih grana: dokazati iz punog N(u), s tlakom, međupojasnim prijenosom i stvarnim toplinskim faktorom, da se potrebna W regeneracija razine m^(1/3) ne može beskonačno održati kroz C-udvostručenja, uz istodobne κ regeneracije i potpisani Gram/W ostatak. Prvo napadati cijele povijesti iz postojećeg registra (uključujući trajnu G6/L5/F4 i sve povratke); refinirati samo kada cijela grana ne može biti dokazana. Uvjetni rezultat zapisati isključivo pod njegova stvarna ograničenja. Nema novog 3DNS runa ni neovisnog matematičkog audita ove nove leme. **Globalna regularnost ostaje otvorena.**
