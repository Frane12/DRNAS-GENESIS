# DRNAS · automatsko smanjivanje nazivnika

Na grani `codex/picard-pass` nova promjena u ovoj mapi ili u datoteci `.github/workflows/drnas-picard-pass.yml` pokreće GitHub Actions. Workflow koristi samo pravo čitanja repozitorija. Svaki prolaz ima svoju mapu rezultata. Nema automatskih izmjena grane ni spajanja na main.

## Pravilo napredovanja

Početni nazivnik je 7. Za svaki d izračunava se novi certifikat za cijeli interval |A| ≤ 1/d. Nakon strogog PASS prelazi se na d − 1. Prvi UNKNOWN završava traženje, a zadnji PASS ostaje sačuvan. Na d = 1 postupak završava bez pokušaja dijeljenja nulom. Tehnička greška zaustavlja postupak i vraća neuspješan izlazni status. Posljednji valjani certifikat nikad se ne zamjenjuje neuspjelim pokušajem.

Zadani kriterij uzima h = 0. Isti se račun zasebno provjerava s polumjerima 0,001, 0,0025 i 0,003 u normi X⁻¹. Za obvezan polumjer od 0,003 odabrati `--radius-micro 3000`. Taj se uvjet zadržava kroz cijeli niz. Prag je 20/77. Stroža kontrola s pragom 1/5 izvještava se odvojeno.

## Pokretanje

Iz ove mape na Linuxu, uz Python 3.11 ili noviji i g++ s OpenMP. Nisu potrebne dodatne Python biblioteke. Ne uključivati optimizaciju -O.

```bash
python3 -m unittest -v
python3 -u scan.py
```

Za drukčiji početak ili obveznu okolinu podataka može se zadati npr. `python3 -u scan.py --start 8 --radius-micro 3000`. GitHub Actions koristi iste parametre. Ponovno pokretanje postojećeg posla na grani ponavlja test. Zeleni status označava uspješno izvršenje programa. Za matematički ishod čitati sažetak i last_pass.json.

## Što se provjerava

Neforsirana periodična 3DNS na torusu perioda 2π s ν = 1/10 i početnim podacima

```text
u₀ = A (sin y, sin z, sin x − cos x sin y) + h
```

Polje h glatko je, realno, solenoidno i srednje vrijednosti nula. Koristi se peti Picardov red, puni rezidual od šestog do desetog stupnja i zajednički smjer pogreške preko svih 19 ljuski aproksimacije. Ograda za rep uključuje sve neobrađene frekvencije. Rezerva ¾D₃ ostaje netaknuta.

Vremenska mreža ima 480 intervala širine 1/24 do T = 20. Na svakom intervalu računaju se ograde kontinuiranih funkcija. Dovoljan je strogi ulaz na jednom provjerenom kraju poluintervala fizičkog vremena (T je višekratnik 0,5), uz zatvorene procjene do te točke. Za nastavak se koristi C = 77/200 na temelju [uparene ocjene Zhang i Liu, propozicija 3](https://arxiv.org/abs/2612.05338). Ako je X = ‖u‖ u X⁻¹, vrijedi X′ + (ν − CX) ‖u‖ u X¹ ≤ 0. Stroga nejednakost X < ν/C daje nastavak. UNKNOWN znači da odabrani postupak nije dao certifikat. Ne označava singularnost. Red i vremenski horizont su fiksni.

## Ponovljivost

Tablica residual_7.txt sadrži 480 redaka i pet stupaca. Svaki stupac je zasebna gornja ograda norme jednog homogenog stupnja j = 6,...,10 za 1/7, u jedinicama 10⁻²⁶. Pri prijelazu na 1/d množi se s (7/d)ʲ uz cjelobrojno zaokruživanje prema gore. To slijedi iz homogenosti svakog člana reziduala. Polje, njegove intervalne ograde, matrice i pogreška računaju se iznova za svaku amplitudu. Kontrolni sažetak tablice provjerava se prije pokretanja. Za nezavisnu provjeru spremljenih ograda pokrenuti `python3 -u residual_cache.py`. Time se ponavljaju racionalna konvolucija, provjera preko rotora i svih 2 400 usporedbi s tablicom.

Rezultati se spremaju u `runs/<UTC>/` i u GitHub Actions artefakt. Datoteka status.json sadrži posljednji pokušaj, last_pass.json posljednji uspjeh kada postoji, a podmape d7, d6 i dalje sadrže pojedinačne ograde, matrice i tragove za ponovnu provjeru. Polja X, E, entry i threshold imaju zajednički nazivnik 10²⁶. X je ograda aproksimacije, E pogreška, a entry njihov zbroj. Ovaj je postupak računalno potpomognut argument za navedenu obitelj. Opća globalna regularnost ostaje otvorena.
