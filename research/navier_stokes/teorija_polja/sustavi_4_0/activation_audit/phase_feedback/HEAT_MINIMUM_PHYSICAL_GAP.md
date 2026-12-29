# DRNAS 4.1.1 • Fizička cijena iznad toplinskog minimuma

**Status: egzaktni identiteti i donje ograde na svakom glatkom prefiksu. Univerzalna kumulativna gornja ograda ostaje OTVORENA.** Bez nove disipacije, bez pretpostavke preokreta i bez trošenja 3/4 D3.

## 1. Konvencije i minimalna akcija

Puni neforsirani 3DNS na R³, ν>0, ili fiksni periodički prostor uz dosljednu normu. Glatko solenoidalno rješenje na [0,h] s konačnim potrebnim normama. L=-Δ, N=-P((u·∇)u), u_t+νLu=N. Sve skalarne sparivanja su realni L² produkti (realni dio u Fourierovom zapisu). Z=||∇u||², U=||u||². Egzaktno <N,u>=0 i U'=-2νZ. Neka su x=u(0), y=u(h).

Označimo λ=ν|ξ|², d=exp(-hλ), w=2λ/(1-d²), w(0)=1/h. Toplinski minimum b je

    b̂(s)=[sinh(λ(h-s)) x̂+sinh(λs) ŷ]/sinh(λh)

s linearnim limesom na nultoj frekvenciji. To je solenoidalni usporedni profil, ne pretpostavljeno NS rješenje. Pišimo g=u-b, B=b_t+νLb, K=g_t+νLg. Tada B_t=νLB, g(0)=g(h)=0, N=B+K, i

    C = ∫₀ʰ ||B||² ds = ∫ w|ŷ-d x̂|² dξ,
    R = ∫ w|x̂-d ŷ|² dξ,
    A = ∫₀ʰ ||N||² ds = C+Q,
    Q = ∫₀ʰ (||g_t||²+ν²||Lg||²) ds = ∫₀ʰ ||K||² ds,
    C-R = 2ν(Z(h)-Z(0)).

Parsevalova mjera mora odgovarati odabranoj domeni; pri periodičkom prostoru sumiramo modove. Miješani integral ∫<B,K>=0 jer B_t=νLB, uz oba nulta ruba g. Ovo je akcija nelinearne sile, ne kinetička disipacija.

## 2. Egzaktni zakon neostvarivosti minimuma

Definiramo m(s)=<B(s),b(s)>. Iz B_t=νLB i b_t=B-νLb slijedi, BEZ nejednakosti,

    m'(s)=||B(s)||²,
    m(h)-m(0)=C.

Stoga nenulta akcija C prisiljava monotoni rast m. Da je b sama fizički ostvariva putanja, morala bi zadovoljiti <B,b>=0 u svakom trenutku zbog energetske neutralnosti nelinearnog NS operatora. To bi dalo B=0, odnosno y=exp(-hνL)x. Ako ΔZ>0, onda C>=2νΔZ>0, pa je toplinski minimum strogo neostvariv. Ne slijedi da stvarni N, Z ili m neke druge putanje imaju univerzalno kočenje.

Za stvarni g, egzaktna povratna reakcija glasi

    m + <B,g> + <K,u> = 0.

Alternativno, isti zakon zapisan preko trzaja:

    N_t-νLN = u_tt-ν²L²u = g_tt-ν²L²g,
    <g_tt-ν²L²g,u> = -||N||².

Druga linija slijedi deriviranjem <N,u>=0 i u_t=N-νLu. Integracijom protiv g dobivamo -Q, a protiv b rub [<g_t,b>]₀ʰ=-C (na oba ruba <g_t,b>=-m). Zbroj daje -A. Ovo su dvije komponente JEDNE akcije, ne zasebne raspoložive rezerve.

## 3. Kvantitativna donja ograda samo iz krajeva i h

Za s∈(0,h), Cauchy–Schwarz na dijelovima [0,s] i [s,h] s g(0)=g(h)=0 daje

    ||g(s)||² <= s(h-s)/h · ∫₀ʰ ||g_t||² <= s(h-s)/h · Q.

Kinetička jednakost daje ||u(s)||<=||x||. Neka β(s)=sqrt(s(h-s)/h)||B(s)||. Prethodni egzaktni zakon zato daje

    |m(s)| <= β(s) sqrt(Q) + ||x|| ||K(s)||.

Iz L² norme po vremenu:

    Q >= ||m||_{L²(0,h)}² /
            (||x|| + (∫₀ʰ β(s)² ds)^(1/2))²
      >= ||m||_{L²(0,h)}² / (||x|| + sqrt(hC)/2)².

Označimo čitavu prvu desnu stranu s G_end. Sve na desnoj strani izračunljivo je iz x,y,ν,h, bez budućeg podatka unutar intervala i bez pretpostavljenog tlaka. Korištenje y za prognozu dopušteno je samo ako je y unaprijed zadan cilj ili certificirana ograda (ne stvarni budući rezultat). Ako C>0, m nije identički nula pa je G_end>0; u trivijalnom nultom rješenju definiramo G_end=0. Još oštrija skalarna implicitna ograda je

    ||x||² Q >= ∫₀ʰ (|m(s)| - β(s) sqrt(Q))_+² ds.

Desna strana je nerastuća u Q, lijeva rastuća. Može se certificirano tražiti najmanji Q koji ispunjava nejednakost. Ne zbrajati ove dvije ograde Q.

## 4. Neovisna egzaktna radijalna/tangencijalna dekompozicija

Ako U>0, istom nelinearnom neutralnošću

    N^- := u_t-νLu = N-2νLu,
    <N^-,u>=-2νZ,
    ||N^-||² = 4ν² Z²/U + ||Π_{u⊥}N^-||².

Integracija = A-2νΔZ. Zato vrijedi

    R+Q = 4ν² ∫₀ʰ Z²/U ds + ∫₀ʰ ||Π_{u⊥}(u_t-νLu)||² ds.

U nuli u moguće je uzeti radijalni dio nula jer je Z=0; za nenulto rješenje ograde vrijede bez pozitivne uniforme donje ograde U. Nasuprot tome pozitivna uniformna cijena iz U sama nije zaključena. Odmah slijedi i krajnja procjena

    R+Q >= 4/h (||x||-||y||)²,

budući da d√U/ds=-ν Z/√U. To je drugi prikaz istog R+Q, pa se može kombinirati maksimumom, nikada zbrojem:

    Q >= max(G_end, [4(||x||-||y||)²/h-R]_+).

Na punom udvostručenju Z(h)=2Z(0)>0

    A/(ν Z(0)) >= 2 + (R+G_end)/(ν Z(0)) > 2.

Ovo je stroga cijena svake pojedine stvarne regeneracije, ali nije utvrđen uniformni pozitivni jaz iznad 2 na svim rekordima. Obična energetska jednakost kontrolira ν∫Z, ne ∫||N||². Ne izvoditi konačnost akcije ili zaključak o singularnosti iz same donje ograde.

## 5. Veza s pet razina DRNAS-a i sljedeći audit

C, R, B, m i G_end računaju se iz dva potpuna profila, dok Q i Π_{u⊥}N^- zahtijevaju stvarnu putanju i puni Lerayev operator. Za fiksnu dekompoziciju N_k=Σ_s N_{k,s}, akcijska gustoća ||N||² je puni Gramov zbroj Σ_{k,s,r} Re <N_{k,r},N_{k,s}>. Njegovi potpisani križni članovi i rođenje novih donora ne smiju se zamijeniti zbrojem zasebnih normi. Norme B,K nisu dodatni izvori ili dodatne disipacije. U svakom sljedećem NEMESIS auditu: isti vremenski rez, rubovi i normalizacija; provjeri m(h)-m(0)=C; A-C=Q; radijalni plus tangencijalni saldo = R+Q; zatim prati normalizirane G_end i Q kroz stvarne uzastopne rekordne intervale. Neovisne prostorne i vremenske kontrole ostaju obvezne. Nije izvršena nova simulacija niti je proglašena nova certifikacija.

Otvoreno: izvesti iz pune dinamike gornju kumulativnu ogradu stvarne akcije (ili drugog već definiranog potpisanog ostatka) dovoljno jaku da je nespojiva s nužnom donjom cijenom. Globalna regularnost OTVORENA.

## Kontrolni računski primjer (nije NS)

Za algebarsku provjeru uzeli smo energetski neutralni dvodimenzionalni model u'=-diag(1,4)u+20Ju s J antisimetričnom rotacijom, x=(1,0), ν=1, h=.07. To je linearni kontrolni model, ne dokaz realizacije u NS. Egzaktno u(t)=exp(-2.5t)(cos(βt)+(1.5/β)sin(βt),20 sin(βt)/β), β=sqrt(400-2.25). Simpson s 20000 podintervala, bez intervalne certifikacije:

```json
{
  "h": 0.07,
  "omega": 20,
  "lambda": [
    1,
    4
  ],
  "x": [
    1,
    0
  ],
  "y": [
    0.20811649619006092,
    0.8290085444491158
  ],
  "Z0": 1,
  "Zh": 2.792333143064994,
  "C": 20.852975884294796,
  "R": 17.26830959816481,
  "A": 24.945247809054713,
  "Q": 4.0922719247598955,
  "m2": 2.5517106961184024,
  "beta2": 0.2424780502708074,
  "rad": 1.3736717592776404,
  "tan": 19.98690976364728,
  "both": 0,
  "G_end": 1.1456420936992124,
  "endpoint_bound": 1.205865554406637,
  "defects": {
    "m": 3.552713678800501e-15,
    "A": 2.1316282072803006e-14,
    "reverse": 2.1671553440683056e-13,
    "C_R": 0
  }
}
```

Svi algebarski defekti su ispod 3e-13 u ovom kontrolnom računu; G_end je pozitivna donja ograda stvarnog Q. Razlika od stvarne NS evolucije ostaje eksplicitna.
