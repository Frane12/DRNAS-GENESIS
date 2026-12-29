# DRNAS Fluid · mobilni puni 64³ arhiv za Codex

Izvorna korisnikova arhiva od 29.12.2026.: `DRNAS-1798567840679-64x3-1798567886865.zip`.
Prenesena je byte-identično u sedam binarnih dijelova radi pouzdanog prijenosa.
Ne otvarati pojedine dijelove kao zasebne ZIP-ove.

## Preuzimanje i rekonstrukcija

Iz direktorija ovog README-a:

```bash
python3 restore.py
unzip -t DRNAS-1798567840679-64x3-1798567886865.zip
```

Skripta provjerava svaki dio, zatim veličinu i SHA-256 cijelog ZIP-a i CRC svih zapisa.
Za Codex nakon preuzimanja repozitorija: učitaj manifest, rekonstruiraj ZIP i pregledaj
README.md iz samog ZIP-a prije analize. To je izvorni mobilni izlaz, ne ovdje
dodatno certificirana simulacija. Sadrži 65 datoteka, uključujući puna polja,
rekordne bilance, pojasne podatke, historiju i stanje fluida.
Nemoj pretpostaviti regularnost niti trošiti rezervu ¾D₃.

SHA-256 izvornika: `2ee753f1512e7bfc9fef5f715b98cc0abad7e8d3246e027875c8c456c68f73a0`.
