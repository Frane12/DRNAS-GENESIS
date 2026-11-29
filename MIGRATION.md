# Migracija GENESIS-a

## Ručno pokretanje kroz GitHub Actions

Ako su tri izvorna ZIP-a već priložena u [izdanju `idemo`](https://github.com/Frane12/DRNAS-GENESIS/releases/tag/idemo), prijeđi na 3. korak. Workflow prihvaća nacrt i objavljeno izdanje s navedenim naslovom, uključujući završnu točku.

1. Otvori [nacrt novog izdanja](https://github.com/Frane12/DRNAS-GENESIS/releases/new) i postavi naslov `DRNAS migration input 0.41.1`.
2. Priloži izvorne datoteke `DRNAS_INTEGRATED_0.32.0_DIO_1.zip`, `DRNAS_INTEGRATED_0.32.0_DIO_2.zip` i `DRNAS_GIT_MIGRATION_KIT.zip` pod tim nazivima. Klikni **Save draft**.
3. Otvori [Migracija DRNAS 0.41.1](https://github.com/Frane12/DRNAS-GENESIS/actions/workflows/migracija.yml), klikni **Run workflow** i odaberi granu `main`.

Workflow provjerava SHA-256 arhiva, rekonstruira jezgru, pokreće testove zadavanja problema i prenosi datoteke na `integration/full-runtime-0411` u [PR-u #2](https://github.com/Frane12/DRNAS-GENESIS/pull/2). Završna provjera preuzima Git i LFS sadržaj u svježi klon i ponovno pokreće testove. Rezultat je u sažetku izvršavanja.

## Arhivski uvoz Git bundlea

Ovo je početni javni korak migracije. Puni Git bundle pripremljen je u radnom okruženju, ali nije još prenesen na GitHub. Ne smatrajte trenutačni podskup samostalnom instalacijom.

Za dovršetak, preuzmite pripremljeni DRNAS-GENESIS.bundle na računalo s Gitom. Repozitorij već ima vlastiti početni commit. Sačuvajte ga i uvezite povijest bundlea bez force pusha:

```sh
git clone https://github.com/Frane12/DRNAS-GENESIS.git
cd DRNAS-GENESIS
git fetch /putanja/do/DRNAS-GENESIS.bundle refs/heads/main:refs/remotes/import/main
git merge --allow-unrelated-histories -X ours --no-edit import/main
git push origin main
```

Pregledajte javnu distribuciju izvora, ugniježđenih arhiva i prava na njih prije prijenosa. Dva velika osnovna ZIP-a 0.32.0 nisu u bundleu; čuvaju se odvojeno. Nije dodana nova licenca. Nakon uvoza ažurirajte status migracije u README-u i izvršite funkcionalne testove.
