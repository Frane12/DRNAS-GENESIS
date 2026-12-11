# CORE-FLUID03 — neperiodičke majorante i autonomno generiranje lema

## R³ normni adapter (nova, ograničena obitelj)

Uzimamo u0 = A sum_i curl(a_i exp(-|x-c_i|²/(2 sigma_i²))) s tri osi, širinama 1,1,3/2 i zadanim centrima. Normalizacija Fourierove transformacije: (2π)^(-3) u unaprijed transformaciji, tako da je konvolucija produkta bez dodatnog faktora. χ^j(v)=∫ |k|^j |vhat(k)| dk, euklidska vektorska norma. Toplinska polja imaju uniformnu ogradu H_j = A sum_i |a_i| sigma_i^(-j-1) E|Z|^(j+1), Z standardni 3D Gauss. Parni momenti 3·5···(2m+1); neparni gornje omeđeni Cauchy–Schwarzom susjednih parnih momenata. Racionalno zaokruživanje prema gore. Ne koristimo periodičke kopije.

Za B(v,w)=P div(v⊗w), kontrakcija punog Lerayevog projektora i |k+l|≤|k|+|l| daju za j≥-1
χ^j(B(v,w)) ≤ sum_{i=0}^{j+1} binom(j+1,i) χ^i(v) χ^{j+1-i}(w).
Za j=-1 to je χ^0(v)χ^0(w); singularnost multiplikatora u k=0 je uklonjena derivacijom. Toplinski propagator kontrahira sve ove norme.

p0=heat(u0), p1=p0−Duhamel B(p0,p0), p2=p0−Duhamel B(p1,p1). Razlike d1=p1−p0, d2=p2−p1. Puni normni polinomi d1 nastaju integriranjem B(p0,p0); d2 integriranjem B(p0,d1)+B(d1,p0)+B(d1,d1). Iz identiteta reziduala R0=B(p0,p0), R1=B(p1,p1)−B(p0,p0), R2=B(p2,p2)−B(p1,p1), računamo pozitivne polinomne majorante. M²=(χ0(p))², F=χ^-1(R), G=χ1(p), sve u smislu gornjih ograda. Ugovor ns_residual dobiva racionalne polinome u θ=t/T i X0=0. Razlike i M² ne preskaču nijedan mod; nema DNS premisa. Formula za d1,d2 ima dodatnu egzaktno-racionalnu kontrolu koeficijenata neovisnu o petlji binomnog produkta.

Ispituju se A=1/100,1/20,1/5, ν=2/25,T=1/10 i redovi 0,1,2. Core bira najveći provjereni vremenski prefiks, pa najmanju ogradu pogreške pri istom prefiksu. NHC/skalarni audit mora proći za svaku objavljenu ogradu. Puni PDE prijenos i normalizacije zahtijevaju zasebnu analitičku reviziju. Ovo je novi normni adapter za specifičnu obitelj, a NE nedostajući GND21 intervalni centar p2/Y, nije neperiodički DNS, nije proizvoljan početni oblik niti globalni dokaz. Novi neovisni 3DNS za ovu obitelj nije izveden; potrebno je razdvojiti periodizacijsku i diskretizacijsku pogrešku prije numeričke usporedbe. GND21 centar, oštriji multiplikatori i opći R³ ostaju otvoreni.

## Generiranje lema

Za 3 i 5 blokova izvorne nenegativne energije/disipacije a,b,d,h i potpisani q slijede egzaktni linearni zadaci za C u sum_{i u odabiru} q_i ≤ C(a0+b0). Odabir svih ili neparnih blokova. Binarna pretraga C, dokaz gornjeg i racionalni kontramodel neposredno manjeg cijelog C, koriste postojeći ns_lemma/NHC. Ako budžet ili audit ne uspije, status PENDING. Kontramodeli bilance nisu kontramodeli PDE, a konačna obitelj nije dokaz univerzalnog kritičnog budžeta. Ovo je automatsko generiranje i provjera strogo ograničene klase lema, ne autonomno dokazivanje svih analitičkih tvrdnji.

Oba adaptera uključena su u postojeći NS lemma continuation, bez novog rasporeda. Odvojene provjere, checkpointi i rezultati; globalna regularnost UNKNOWN, bez automatskog prijema teorema u dokaznu memoriju. Pri objavi koda CI i stvarni rezultati još moraju biti potvrđeni.

## CORE-FLUID04 — automatska eskalacija reda

Prvi izvršeni panel (run 48788457631) daje pri A=1/5 pokrivenost 89/2560, 39/512, 127/1280 za p0,p1,p2, uz T=1/10. Novi algoritam zadržava svih devet početnih kontrola, zatim za nedovoljne ograde generira p3, pa po potrebi p4 iz egzaktne Duhamelove rekurzije razlika d_n. Nema resetiranja početnog stanja ili promjene viskoznosti. Polinomi višeg stupnja predaju se starom ugovoru s najviše devet koeficijenata: za θ∈[0,1] sve nenegativne članove stupnja >8 dodajemo koeficijentu θ^8. Ovo je gornja ograda cijelog polinoma, ne odbacivanje frekvencija ili članova. Koeficijenti se zaokružuju prema gore. Rekurzivna implementacija prvih dvaju redova mora se egzaktno slagati s prethodnim formulama, a svaki novi rezidual mora imati početni vremenski red barem n. Postojeći skalarni audit ponovno provjerava svaki rezultat. Nakon uspjeha prestaje eskalacija za taj ulaz; nakon neuspjeha p4 ostaje otvorena obveza. Proširenje horizonta je sljedeća označena meta, nije još izvedeno. Nema novih DNS, niti dokaza globalne regularnosti.

## CORE-FLUID05 — samostalno produljivanje vremenskog horizonta

Izvršavanje 48789619221 potvrdilo je p3, A=1/5, ν=2/25 i T=1/10 uz uvjetnu ogradu X=4167800675981249/250000000000000000. Novi program r3_horizon.py prvo ponovno provjerava taj skalarni certifikat kroz postojeći Core. Zatim pokušava dvostruki horizont do registrirane granice 8/5. Na svakom cilju p3/p4 i četiri/šesnaest vremenskih segmenata. Za pozitivni puni polinom P(t) egzaktno računamo koeficijente P(a+hθ) binomnim razvojem, potom konzervativno skupljamo više stupnjeve u θ^8 i zaokružujemo prema gore. Ne resetiramo pogrešku između segmenata; referenca je uvijek ista originalna Picardova definicija s t=0. Svaki prikazani prefiks ponovno prolazi zaseban skalarni audit; prekoračenje ugovornog limita, nedovoljna ograda i istek budžeta zasebni su ishodi.

Ako nijedan od četiri kandidata ne zatvori novi cilj, slijedi do pet bisekcija između zadnjeg uspješnog i neuspješnog cilja. To je samo pretraživački interval, ne dokaz monotonosti metode ni gornja granica postojanja NS rješenja. Spremaju se najbolji potpuno pokriven cilj i najdulji neovisno provjeren prefiks, svaki s identitetom referentnog zadatka. Zajednički rok, zaključavanje obitelji i postojeći checkpointi; bez novog rasporeda. Granica 1.6 i maksimalni red 4 namjerni su sigurnosni limiti ovog eksperimenta. Nakon iscrpljenja metoda potrebna je nova oštrija referenca ili analitička toplinska ograda; automat ne dokazuje nepoznatu lemu samim ponavljanjem. Nema novog DNS, opći R³ UNKNOWN.
