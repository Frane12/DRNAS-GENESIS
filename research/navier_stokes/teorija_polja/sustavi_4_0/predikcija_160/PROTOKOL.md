# FIELD-PRED160 · protokol prije nove evolucije

Polazni main 8e127de26ec43235ac461f1693c479e1fcfa7f6f, prethodna integracija 810ae72. Izvor je MIX160, zadotsona, SHA-256 9d191c1ed6100b7e6e0b3cf72d3cf623875b337f61883dfe9a9ca06abaaa4c4a. Pregledani su raniji rezultati za H i H′, uključujući poznatu razliku MAC i PDE. Usporedba s arhivom je retrospektivna.

1. Svi raspoloživi puni presjeci, pomak faze svake MAC komponente za pola ćelije, koordinatni rez K=52, puni Leray, ν=0.004, torus sa sredinama. Z je dvostruka MAC konvencija uz kontinuumski simbol na interpolantu. Računati i kontrolu s drugim rezom. Bez sile i bez upotrebe zaštićenih ¾D₃.
2. Cilj je Y=Z′. Prognoza za susjedni par 573→574 je Y(0)+h Z″(0). Očekivanje na interpolantu je pozitivan Y uz pad na koraku. Zasebno usporediti prognozu bez kvartičnog člana, predznak reakcije tlaka i puni potpisani prijenos. h je razlika vremena snimki. Ni za jedan koeficijent prognoze ne koristi se završno polje.
3. Neovisna kontrola za isti početak je lokalni RK4 s prepolavljanjem koraka i povećanjem prostornog reza. Prag relativnog H² ostaje 1e-6. Ne prenositi uspjeh s lokalnog kontinuumskog testa na izvornu MAC putanju.
4. Iz jedne početne snimke računati pomoćnu putanju kolokacijom, s provjerom punog PDE reziduala i ocjenom pogreške preko stabilnosti perturbacije. Razdvojiti analitički dokaz, numerički izračun konstanti i intervalsku ovjeru. Svaki neuspjeh ostaje.
5. Tek poslije točaka 1–4 analizirati cijenu prolaska iz rekorda u rekord na istoj putanji. Sačuvati i nedovršenu etapu.
