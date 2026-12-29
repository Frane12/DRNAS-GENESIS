# Lokalna ograda za puni nelinearni MAC sustav

Promatramo periodičku neforsiranu 3D mrežu s razmakom h, solenoidalne brzine na licima, ortogonalnu projekciju P, pozitivni operator L = −Δ_h i vremenski kontinuiranu jednadžbu u′ = B(u,u) − νLu. Norma je korijen prostorne sredine kvadrata. Z = ⟨u,Lu⟩. Polazni u je projekcija snimke. Cijeli tlak je sadržan u P.

## 1. Zašto se ostatak može ograditi

Neka τ_j označava pomak za jednu ćeliju. Za komponentu i i smjer j postavi a = b_j + τ_i b_j i d = (τ_j c_i − c_i)/h. U B(b,c) primjenjuje se P na zbroj po j članova −(ad + τ_j⁻¹(ad))/4. Za solenoidalan b vrijedi ⟨c,B(b,c)⟩ = 0 kad je c solenoidalan. Naime, u zbroju prije projekcije dobije se a puta razlika kvadrata c_i. Nakon prijenosa razlike na a, zbroj po j jednak je zbroju divergencije b i njezina pomaka za i. Obje su nula. P djeluje kao identiteta na testnu brzinu.

Za matricu S(c) s elementima S_ij = max |(τ_j c_i − c_i)/h| slijedi ‖B(b,c)‖₂ ≤ ‖S(c)‖_F ‖b‖₂. Svaki od dva pomaknuta člana daje najviše 2 ‖b_j‖₂ S_ij prije faktora 1/4. Ortogonalna projekcija ima normu jedan.

## 2. A priori od jedne pune snimke

F(u) = B(u,u) − νLu. Postavi f = F(u), g = [B(u,f) + B(f,u) − νLf]/2 i v(s) = u + sf + s²g. Kvadratni oblik dinamike daje točan ostatak F(v) − v′ = s²r₂ + s³r₃ + s⁴r₄.

- r₂ = B(u,g) + B(g,u) + B(f,f) − νLg
- r₃ = B(f,g) + B(g,f)
- r₄ = B(g,g)

Za e(s) = u(s) − v(s) u energijskoj jednadžbi nestaju B(v,e) i B(e,e). Preostaje B(e,v), koji kontrolira K = ‖S(u) + T S(f) + T² S(g)‖_F za s od 0 do T. Viskozni član je nepozitivan i može se izostaviti. Iz e(0)=0 i Grönwallove nejednakosti slijedi

    ‖e(T)‖₂ ≤ η = exp(KT) Σ_{i=2}^4 T^(i+1) ‖r_i‖₂ / (i+1).

Time se ne troši ¾D₃. Primjenom ‖L‖ ≤ 12/h² i razvojem Z(v) dobije se

    |Z(u(T)) − Z(u) − T Y − T² Z″/2|
       ≤ |2T³⟨f,Lg⟩ + T⁴⟨g,Lg⟩| + 2‖Lv(T)‖₂ η + 12η²/h²,
    Y = 2⟨Lu,f⟩,    Z″ = 2⟨f,Lf⟩ + 4⟨Lu,g⟩.

K, r_i i ostali članovi ograde računaju se iz početnog stanja i izabranog horizonta. Mjerenje u sljedećoj točki koristi se tek za provjeru. Za promjenjiv korak T je poznati predloženi razmak. Za usporedbu faza posebno je zadan isti T.

## 3. Jednako vrijeme za NEMESIS ±

U oba pokusa N = 32 i ν je FP32 vrijednost 35/5631. Uzimamo T = 0,004, neovisan o različitim adaptivnim koracima. Sljedeće su zaokružene procjene za promjenu pune Z, u jedinicama 10⁻⁶.

| Faza | Predviđanje | Ograda pogreške | Raspon, približno | RK4 u dva polukoraka |
|---|---:|---:|---:|---:|
| + | 17,798 | 5,058 | [12,74, 22,86] | 17,685 |
| − | −122,44 | 5,210 | [−127,65, −117,23] | −122,535 |

Obje putanje počinju s malom negativnom Y na ovoj mreži. Pozitivni par za to vrijeme već nadoknađuje početni pad. Usporedba počiva na stvarnoj MAC projekciji. Dvije diskretne početne vrijednosti Y malo se razlikuju. Egzaktne jednakosti Fourierova para u kontinuumu ne pripisujemo FP32 poljima.

Izvod vrijedi u egzaktnoj aritmetici za poludiskretni sustav. Skripta local_bound.py koristi FP64 bez intervalskog zaokruživanja prema van. Testira normu projekcije, poništenje advekcije u energiji, polinom ostatka, razvoj Z i na 32³ uspoređuje jedan RK4 korak s dvama polukoracima. FP32 izlaz simulatora ima vlastitu pogrešku integracije i zaokruživanja. Račun ne ograđuje tu pogrešku, prostornu pogrešku prema kontinuumu ni kumulaciju kroz proizvoljan broj rekorda. Faktor 12/h² i K zahtijevaju dodatnu kontrolu pri profinjenju mreže.
