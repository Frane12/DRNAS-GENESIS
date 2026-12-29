# DRNAS – tangenta koja prethodi stvarnim obratima

29.12.2026. **Egzaktni identitet za fiksnu težinu, lokalni FP64 periodički test.** Bez nove sile ili disipacijske rezerve; ¾D₃ netaknuto.

Na istom neforsiranom u_t=f=N(u)−νLu, s fiksnom nenegativnom Fourierovom težinom w, E_w=Σw|û|²/2, Y=E_w'=F−D, F=Σw Re(û*·N̂), D=νΣw |k|²|û|². Diferenciranje pune jednadžbe bez zamrzavanja donora daje

    Y' = A + B − D'
    A = Σw Re(f̂*·N̂)
    B = Σw Re(û*·DN(u)[f]̂)
    D'=2νΣw |k|² Re(û*·f̂).

A nije univerzalno nenegativan, B nije univerzalno negativan: predznake mjerimo, ne pretpostavljamo. Koristimo iste 16 fiksne težine prostornih pomaka iz ../README.md i w=|k|² (ID 16, E=Z/2). Puni Leray tlak sadržan u N i DN. Nema fizičkog dodavanja izvora.

Ponovljene su točno tri postojeće putanje iz t=0 (shear32half, tg32, tg48), bez novog početnog polja. Sve vremenske točke i Y u svih 16 pomaka identične su prethodnom zapisu (maksimalna razlika 0). 54 uzorkovana prijelaza (14,20,20; prostorni pomaci i kontrole nisu neovisni događaji). Na lijevom uzorku prije svake promjene predznaka vrijedi A>0,B<0,D'>0, a Y' ima predznak smjera prijelaza. To je empirijski uzorak ovih putanja, ne dokaz univerzalnog predznaka. Na tg48 lijevo od vrha ukupnog Z, t=2.7225, A=.0639653234, B=−.0587041498, −D'=−.0425081658, Y'≈−.0372469922. F' je i dalje pozitivan, ali viskozna cijena raste brže.

Prediktivni replay: na prvoj dostupnoj točki s 0<−Y/Y'≤.1 izdaje se prognoza t−Y/Y', zatim se preskače razdoblje .1 za isti kanal. Ne koristi buduće vrijednosti u predviđanju. Prag nije unaprijed preregistriran prije starog eksperimenta. 53 alarma, 36 ima cijeli opaženi bracket unutar horizonta, 17 bracket presijeca kraj horizonta i ne mogu se označiti PASS ili FAIL. Jedan opaženi prijelaz bez takve prognoze. Vremena dobivena linearnom interpolacijom Y nisu rigorozni certifikati. Prisutan simetrijski duplikat x/y i kontrole rezolucije; 54 nije broj neovisnih eksperimentalnih polja.

## Matematička klasifikacija

Dovoljan uvjet za klasu preokreta +→− na budućem horizontu T: Y(0)>0, egzaktni Y'(0), dokazani zajednički M s |Y''|≤M kroz [0,T] i Y(0)+T Y'(0)+MT²/2<0. Za −→+ koristi suprotnu ogradu. To je uvjetna, ali valjana tvrdnja za bilo koje glatko rješenje koje zadovolji hipoteze. Treba dokazati M iz pune dinamike i početnog polja, ne ga naknadno prilagoditi izmjerenom obratu. NS simetrije (na odgovarajuće skaliranoj domeni) daju egzaktne obitelji, a stabilnost strogo ograđenih predznaka daje lokalne kontinuirane klase. Ne tvrditi neovisnost o proizvoljnim viskoznostima/fazama.

## Reprodukcija

Isti pinned C++ solver iz 45e779e7 kao u ../README.md; izgraditi probe.cpp, pa:
    
    ./probe shear32half 32 4 0 .004 4
    ./probe tg32 32 2 4 .02 12
    ./probe tg48 48 2 4 .02 12
    python3 analyze.py

Rezultati ostaju NUMERICAL_ONLY: strogi H² gate prethodnih putanja nije prošao. Globalna regularnost otvorena.
