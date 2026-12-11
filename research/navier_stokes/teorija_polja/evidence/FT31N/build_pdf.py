from pathlib import Path
from xml.sax.saxutils import escape
from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER, TA_LEFT, TA_RIGHT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.units import mm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, PageBreak, Table, TableStyle, KeepTogether
from pypdf import PdfReader, PdfWriter

ROOT = Path(__file__).resolve().parents[5]
THEORY = ROOT / "research/navier_stokes/teorija_polja"
OLD = THEORY / "DRNAS_Sinteza_2_8_predikcije_3DNS.pdf"
OUT = THEORY / "DRNAS_Sinteza_2_9_EXIT04.pdf"
DRAFT = OUT.with_name("DRNAS_Sinteza_2_9_front.pdf")

font_dir = Path("/usr/share/fonts/truetype/dejavu")
pdfmetrics.registerFont(TTFont("DV", str(font_dir / "DejaVuSans.ttf")))
pdfmetrics.registerFont(TTFont("DVB", str(font_dir / "DejaVuSans-Bold.ttf")))
pdfmetrics.registerFont(TTFont("DVI", str(font_dir / "DejaVuSans-Oblique.ttf")))
pdfmetrics.registerFontFamily("DV", normal="DV", bold="DVB", italic="DVI", boldItalic="DVB")

navy = colors.HexColor("#17324D")
teal = colors.HexColor("#187C80")
pale = colors.HexColor("#EAF2F4")
line = colors.HexColor("#C9D7DD")
ink = colors.HexColor("#17212B")
muted = colors.HexColor("#586B78")

styles = getSampleStyleSheet()
styles.add(ParagraphStyle(name="Cover", fontName="DVB", fontSize=26, leading=31, textColor=navy, spaceAfter=8))
styles.add(ParagraphStyle(name="Deck", fontName="DV", fontSize=11, leading=16, textColor=muted, spaceAfter=12))
styles.add(ParagraphStyle(name="H1x", fontName="DVB", fontSize=16, leading=20, textColor=navy, spaceBefore=1, spaceAfter=8))
styles.add(ParagraphStyle(name="H2x", fontName="DVB", fontSize=11.2, leading=14.5, textColor=teal, spaceBefore=7, spaceAfter=4))
styles.add(ParagraphStyle(name="Bodyx", fontName="DV", fontSize=9.2, leading=13, textColor=ink, spaceAfter=5))
styles.add(ParagraphStyle(name="Smallx", fontName="DV", fontSize=7.8, leading=10.4, textColor=ink, spaceAfter=2))
styles.add(ParagraphStyle(name="TableHead", fontName="DVB", fontSize=7.8, leading=10.4, textColor=colors.white, spaceAfter=2))
styles.add(ParagraphStyle(name="Formula", fontName="DVB", fontSize=10.2, leading=15, textColor=navy, leftIndent=8, rightIndent=8, spaceBefore=4, spaceAfter=7))
styles.add(ParagraphStyle(name="Callout", fontName="DVB", fontSize=10, leading=14, textColor=navy, backColor=pale, borderColor=line, borderWidth=.7, borderPadding=8, spaceBefore=4, spaceAfter=8))
styles.add(ParagraphStyle(name="Centerx", fontName="DVB", fontSize=10, leading=14, textColor=navy, alignment=TA_CENTER))
styles.add(ParagraphStyle(name="Foot", fontName="DV", fontSize=7.2, leading=9, textColor=muted))


def P(text, style="Bodyx"):
    return Paragraph(escape(text), styles[style])


def Rich(text, style="Bodyx"):
    return Paragraph(text, styles[style])


def table(rows, widths, font=7.7, repeat=1):
    cooked=[]
    for r, row in enumerate(rows):
        cooked.append([P(str(cell), "TableHead" if r == 0 else "Smallx") for cell in row])
    t=Table(cooked, colWidths=widths, repeatRows=repeat, hAlign="LEFT")
    t.setStyle(TableStyle([
        ("BACKGROUND", (0,0), (-1,0), navy),
        ("TEXTCOLOR", (0,0), (-1,0), colors.white),
        ("FONTNAME", (0,0), (-1,0), "DVB"),
        ("ROWBACKGROUNDS", (0,1), (-1,-1), [colors.white, colors.HexColor("#F4F7F8")]),
        ("GRID", (0,0), (-1,-1), .35, line),
        ("VALIGN", (0,0), (-1,-1), "TOP"),
        ("LEFTPADDING", (0,0), (-1,-1), 5), ("RIGHTPADDING", (0,0), (-1,-1), 5),
        ("TOPPADDING", (0,0), (-1,-1), 4), ("BOTTOMPADDING", (0,0), (-1,-1), 4),
    ]))
    return t


def footer(canvas, doc):
    canvas.saveState()
    w,h=A4
    canvas.setStrokeColor(line); canvas.setLineWidth(.5)
    canvas.line(18*mm, 14*mm, w-18*mm, 14*mm)
    canvas.setFont("DV", 7.2); canvas.setFillColor(muted)
    canvas.drawString(18*mm, 9.5*mm, "DRNAS · sinteza 2.9 / integrirana dopuna · 11.12.2026.")
    canvas.drawRightString(w-18*mm, 9.5*mm, f"Dopuna {doc.page}")
    canvas.restoreState()


doc=SimpleDocTemplate(str(DRAFT), pagesize=A4, rightMargin=18*mm, leftMargin=18*mm, topMargin=17*mm, bottomMargin=20*mm, title="DRNAS — Objedinjena sinteza teorije fluida 2.9", author="DRNAS-GENESIS | Frane Drnas", subject="EXIT04: energetski potencijal, parna geometrija, tlačno istezanje i održivost spektralnog napajanja")
story=[]

# 1. New cover and status.
story += [Spacer(1,12*mm), P("DRNAS / TEORIJA POLJA FLUIDA", "H2x"), P("ISTRAŽIVAČKO IZDANJE 2.9", "Cover"), P("Integrirana dopuna: energetski potencijal, toplinska memorija, spektralni rep i parna geometrija", "Deck")]
story += [Rich("<b>Stanje teorije:</b> uvjetni skalarni i periodički rezultati prošireni su; globalna regularnost za proizvoljan glatki ulaz na R³ ostaje <b>UNKNOWN</b>.", "Callout")]
story += [P("Ovo izdanje stavlja nove dopune na početak i zatim čuva cijelu sintezu 2.8 kao prethodni referentni tekst. Nove formule i rezultati nisu automatski prihvaćeni teoremi. Brojčane usporedbe periodičkih DNS-a ostaju odvojene od punih prostornih PDE ograda.")]
story += [P("Što je dodano", "H2x")]
story += [table([
["Dio", "Što donosi", "Status"],
["Core", "Racionalni Cauchy–Lyapunov budžet za integriranu χ¹ pogrešku, računat iz već prihvaćenih panela.", "Uvjetni postprocesor; ne mijenja prihvatni kriterij."],
["R³ referenca", "Pooštrena puna Gaussova toplinska majoranta i .015 dulji prihvaćeni prefiks.", "Naslijeđene PDE premise nisu neovisno certificirane."],
["Spektralni rep", "Razdvojeni obrat ukupne enstrofije, repni dotok, disipacija, rez ljuske i ponovno punjenje.", "Periodički eksperimenti; bez prostorne konvergencije."],
["Filtrirano polje", "FT31-N/O bilanca, afina/Hermiteova dekompozicija i lokalni tok.", "Snapshot dijagnostika; nema zatvaranja prostornog toka."],
["Materijalni tok", "Egzaktni materijalni energetski identitet i shear kontrola ponovnog napajanja.", "Identiteti i periodički testovi; nema opće R³ ograde."],
["Tlačni odziv", "Točna Hessianova formula kroz cijelu spojnicu materijalnog paketa.", "Line-integral pilot; ostatak i konvergencija nisu uniformno ograđeni."],
["Parna geometrija", "Relativna energija, usmjereni diferencijski gradijent i kumulativni budžet kompresije.", "Egzaktne kinematičke relacije; konačni periodički uzorci ne daju R³ ogradu."],
["Tlačno istezanje", "Evolucija enstrofijskog napajanja i egzaktni primjeri oba predznaka tlačnog člana.", "R³ lokalizacija predznaka nije DNS, a kontrola pozitivnog vremena ostaje otvorena."],
["Sitan spektralni rep", "Kapacitet izravnog izvora J, prijenos H i fazne kontrole uz očuvane modalne energije.", "Kapacitet nije zatvoreno gašenje; fazni pokusi ne daju trajnu ogradu."],
["Normalizirani obrat", "Skalno nepromjenjiv višak istezanja nad viskoznom disipacijom.", "Periodički obrati su uzorkovani, ne intervalno certificirani."],
["Vrtložni maksimum", "Točna kinematika pomičnog vrha i pojašnjenje uloge Hessiana.", "Konačni Galerkin pilot; nije kontinuumski PDE certifikat."],
], [28*mm, 89*mm, 52*mm])]
story += [Spacer(1,4*mm), P("Glavni tekst počinje pregledom rezultata novih paketa. Potpuna sinteza 2.8, 87 stranica, slijedi iza ove dopune bez izmjena.", "Smallx"), PageBreak()]

# 2. Core inequality and upgrade.
story += [P("1. Energetski potencijal i Core nadogradnja", "H1x"), P("Coreovo postojeće polazište ostaje nejednakost iz CORE-FLUID01. X mjeri kritičnu χ⁻¹ pogrešku, D njezinu χ¹ disipaciju, M normu referentnog polja, a F puni rezidualni izvor.")]
story += [Rich("X′ + (ν − X)D ≤ 2 M √(XD) + F", "Formula")]
story += [P("Ako je na svakom prihvaćenom panelu cijela putanja ispod Uᵢ<ν, definiramo H(x)=−log(1−x/ν). Dijeljenje s ν−X i Cauchy–Schwarz daju sljedeći budžet:")]
story += [Rich("A = H(X₀) + Σ fᵢ/(ν−Uᵢ)       B = 4 Σ mᵢUᵢ/(ν−Uᵢ)²<br/>J = ∫D dt ≤ ((√B + √(B+4A))/2)²<br/>∫χ¹(u) dt ≤ J + Σgᵢ", "Formula")]
story += [P("fᵢ, mᵢ i gᵢ su pune panelne gornje ograde za F, M² i χ¹(p). Početna pogreška i skokovi reference u cijelosti se prenose; ništa se ne resetira. Za racionalni upper bound koriste se H(x)≤x/(ν−x) i ΔH≤j/(ν−x−j), a korijeni se zaokružuju prema gore.")]
story += [Rich("Ovo je dodatni izlaz auditora iz već prihvaćenih scalarnih panela. Stari strogi prvi dodir, ugovor i prihvatni uvjeti ostaju isti. Core ne provjerava PDE provenijenciju tih panela.", "Callout")]
story += [P("Zašto se ne kopira jači rezultat", "H2x"), P("GAP-DISCOVERY02 koristi koeficijent samointerakcije K=1/2 i miješani član M√(XD). CORE-FLUID01 trenutno kodira samointerakciju X i miješani član 2M√(XD). Dok se jača nejednakost ne izvede neovisno na istoj normi i normalizaciji, GAP brojevi nisu Coreov rezultat.")]
story += [PageBreak()]

# 3. Scalar gains and heat.
story += [P("2. Rezultati skalarnih lanaca i toplinske reference", "H1x"), P("Odvojeni GAP-DISCOVERY02 postprocesor za K=1/2, uvjetno na naslijeđene PDE majorante, daje:")]
story += [table([
["Ulazni lanac", "Kraj prefiksa", "Fiksna rezerva", "H + Cauchy–Schwarz", "Oštrenje"],
["Coreov omotač, h=.01", "T=2.34", "19380.990960", "26.376868", "734.77×"],
["JOINT-HEAT, h=.005", "T=2.355", "19283.774628", "26.155364", "737.28×"],
], [40*mm, 24*mm, 33*mm, 34*mm, 30*mm])]
story += [Spacer(1,3*mm), P("Te brojke su gornja ograda integrirane χ¹ količine. Završni X nije smanjen ovim postprocesiranjem, a opća globalna norma nije ispod izlaznog praga. Najmanja stroga logaritamska margina arhivskog audita bila je 2.62×10⁻¹⁷, pa je neovisni pregled PDE ulaza i dalje obvezan.")]
story += [P("JOINT-HEAT01", "H2x"), P("Analitička Gaussianova formula obuhvaća cijeli R³ Fourierov spektar i poboljšava samo ulazne majorante. Na T=1.93: ∫M² .544761→.412036 (−24.36%); ∫F .045574→.034337 (−24.66%); X .142341→.061542 (−56.76%). 25/25 dodatnih numeričkih kvadratura bilo je ispod nove ograde, ali to nije intervalni dokaz.")]
story += [Rich("Pri h=.005 prihvaćeni vremenski prefiks završava na T=2.355, samo .015 dulje. X=.150292 ostaje blizu skalarne barijere .159984. Za globalni izlaz još treba χ⁻¹(p(T))+X(T)<2ν=.16.", "Callout")]
story += [P("EXIT03, odvojena posebna obitelj", "H2x"), P("Za A=.142 i χ⁻¹(w₀)≤.002 izvještava se uvjetni strict global exit na T=1.8: .20746544 < 16/77=.20779221, margina .00032677. To vrijedi samo za deklariranu obitelj i naslijeđene PDE premise uz neovisnu recenziju pending. Za A=.2 dobiveni su samo konačni prefiksi; globalni izlaz nije zatvoren. Niti jedan rezultat ne pokriva proizvoljan glatki ulaz.")]
story += [PageBreak()]

# 4. Spectral experiments.
story += [P("3. Što se događa s napajanjem i repom", "H1x"), P("Ponovno analizirani periodički Fourier–Galerkinovi uzorci uglavnom su N=32/48, ν=.003, oko t=8.8–9.5. Tablica razdvaja mjerenja koja se lako zamijene.")]
story += [table([
["Dijagnostika", "Rezultat", "Ograničenje"],
["Ukupni obrat i repni dotok", "F=I−νP mijenja znak oko t≈9.1–9.2; u uzorku t=9.2 rep K≥12 još ima pozitivan trenutni dotok ≈.001153.", "Uzorkovana interpolacija, ne vremenski intervalni certifikat."],
["Jednokratni rez ljuske 8–12", "N48: repni neto dotok pao 68.39% (0.060418→0.019097); uklonjeno 5.81% ukupne energije.", "Puna NS poslije vrati 45.08% kontrolne energije ljuske; trajna projekcija mijenja jednadžbu."],
["Raspodjela jednakog energetskog poremećaja", "U 24 pregledana polja diskretni optimum uklanjao je 5% ukupne energije pretežno iz ljuske 8–12; to je 86.1% te ljuske.", "Nije kontinuirani optimum ni spontano slabljenje; ukupne energije ljuski nisu usporedive."],
["Ponovno punjenje", "N48 pri 0.6: omjer repne energije .450/.735/.945 za K=12/16/20.", "Početno uklonjena ukupna energija .402%–5.969%, nije jednak poremećaj."],
["Koherencija ljuske", "Jedan pomak snizi početni Π/D 17%; kasnije se omjer vrati blizu kontrole. Drugi predznak završi s .0796% više repne energije.", "Trenutno slabljenje nije trajno odvajanje ni univerzalni zakon faze."],
["Modalno slabljenje", "Unutarnja promjena modova objašnjava 81.36%/97.23% pada Π/D u dva slučaja.", "Dominantni mehanizam ovisi o rezoluciji: polarizacija N32, amplitudno preslagivanje N48."],
], [34*mm, 65*mm, 62*mm])]
story += [Spacer(1,3*mm), P("Smjer rada je potpisana trojna interakcija kroz više ciklusa, uz istodobno praćenje ukupne enstrofije, repne energije, dotoka i disipacije. Rezovi, jednakoenergetske perturbacije i relativni fazni pomaci nisu ista intervencija. Nema zatvorene prostorne konvergencije ni R³ zaključka.")]
story += [PageBreak()]

# 5. J/K/L/M.
story += [P("4. FT31-J/K/L/M — kandidati i mjesta gdje most puca", "H1x")]
story += [table([
["Slijed", "Korisna relacija ili nalaz", "Što još nedostaje"],
["J · tangenti", "G′=2(I−νP); puna PDE derivacija razlikuje se od projicirane Galerkinove. N96/N128 znak F′ na terminalnom polju nije prostorno konvergirao.", "Međupolja oko t=9.1–9.2 i intervalni puni ostatak."],
["K · rep", "|I(w)|≤X_wP_w; dovoljan prag X_w≤(1−ε)ν uz ostale kontrolirane članove.", "Na N128: X_w/ν=.1780 za κ=8 i .02214 za κ=16; prag nije ostvaren tim normativnim boundom."],
["L · signed H¹", "Kubna ekspanzija zadržava predznak Fμ(s), linearni član i disipativnu rezervu; oštrija od apsolutne snapshot ograde.", "C_s,L_s,Fμ(s),L_p i rezidual nemaju uniformne vremenske certifikate; izmjeren H¹ ostatak nije certifikat."],
["M · pomični vrh", "(log m_peak)″=D_tβ−(∇β)ᵀH⁻¹∇β; Hessian negativan daje nenegativnu korekciju gibanja vrha.", "81/81 identiteta su konačni Galerkin; pratiti više vrhova, projekcijski ostatak i degeneraciju."],
], [27*mm, 70*mm, 64*mm])]
story += [Spacer(1,4*mm), P("U M pilotu osam opažanja imalo je negativnu materijalnu akceleraciju, ali pozitivnu akceleraciju vrha. To objašnjava zašto promatranje jednog materijalnog vrtloga ne određuje automatski maksimum cijelog polja. Nije dokaz singularnosti niti njezine nemogućnosti.")]
story += [Rich("PR #372, #373 i #374 ostaju otvoreni u presjeku maina. Njihovi uspješni workflowi ne zamjenjuju audit znanstvenih pretpostavki niti status spajanja.", "Callout")]
story += [PageBreak()]

# 6. Current open-branch audit and useful additions.
story += [P("5. Otvorene grane: što je dovršeno i što stvarno slijedi", "H1x"), P("Uspoređeni su točni headovi i workflow poslovi 11.12.2026. Sve tri grane ostale su otvorene. Zeleni workflow potvrđuje prolaz navedenih računskih provjera, ne dokazuje PDE premise ni globalnu regularnost.")]
story += [table([
["Grana", "Točni head i workflow", "Pouka"],
["FT31-H/I (#372)", "31f815e · run 48800919422 · 3/3 DNS poslova SUCCESS; tri artefakta.", "Fina usporedba i tangentni/spektralni obrat još nisu zatvoreni."],
["CORE-EXIT01 (#373)", "1fc7b5a · run 48802459807 · exact/core/PDF 3/3 SUCCESS.", "Izričit mali podatkovni razred; parni skalarni nastavak do T=.4 ostaje uvjetan."],
["FT31-J (#374)", "d5823b0 · run 48820922888 · 3 DNS + exact-core 4/4 SUCCESS.", "DNS do T=9.5; sirovi artefakti nisu neovisno preračunati ovdje."],
], [31*mm, 65*mm, 65*mm])]
story += [P("FT31-H/I: prostorna N96→N128 razlika pri dt=.00625 doseže 1.17% u G, 8.34% u I i 7.74% u P; zasebna N128 vremenska usporedba je mnogo bliža. U uzorkovanom obratu 9.1–9.2, 87.3% promjene F=I−νP dolazi iz porasta viskoznog člana, što je bilanca, ne uzročna ablacija. N128-fine završna polja pri T=12 imaju svih sedam radijalnih ljuski neto negativnih, dok |k|≥16 nosi 34.30% G i 79.09% νP. Nema polja na samom obratu.")]
story += [P("FT31-H daje uvjetnu usmjerenu enstrofijsku razgradnju i integrabilnu ogradu fiksnog poprečnog Fourierova cilindra za svaki fiksni κ. To ne prolazi granicom κ→∞ niti kontrolira preostali 3D dio. FT31-I/J/K mogu zatvoriti visoki dio samo ako se dodatno dokaže integrabilnost njegova potpisanog ostatka ili prag samonapajanja. Na terminalnom N128 polju omjer I(w)/(νP_w) za κ=8/16 iznosi .17804/.022139, ali samo u jednom trenutku.")]
story += [P("CORE-EXIT01: egzaktna radijalna ograda za zadanu trogaussovsku obitelj, uz A≤.133, ν=.08 i perturbaciju χ⁻¹(v₀)≤.001, daje χ⁻¹(u₀+v₀)≤.2076243084<16/77=.2077922078. Poznata Lei–Lin mala-podatkovna teorija onda daje globalno blago rješenje za tu deklariranu klasu (Hˢ, s>5/2). To je ograničen eksplicitni razred i primjena poznatog praga; nije rješenje općeg R³ problema. Zasebno, isti #370 skalarni prefiks do T=.4 ima točkastu pogrešku ≤.0478659982 u paired audit-u. Niti jedan rezultat ne produljuje taj prefiks.")]
story += [P("FT31-J (#374) zadržava disipaciju i dobiva alternativnu ogradu niskopoprečnog dijela. Njezin visoki ostatak traži integrabilnost koja nije dokazana. Native Core potvrđuje samo dvije racionalne afine implikacije i odbacuje dvije relaksacije kontraprimjerima. Tri puna periodička pokretanja završila su na T=9.5 s po 96 dijagnostičkih uzoraka; checkpointi i prostorna konvergencija još čekaju zasebnu reviziju.")]
story += [Rich("Ove grane su otvorene. U main je prenesen pregled i granica zaključaka; ne preuzimaju se kao admitted theorem niti se njihova još neauditirana DNS sirovina predstavlja kao neovisni rezultat.", "Callout"), PageBreak()]

# 7. Next steps and scope.
story += [P("6. Nastavak i granice zaključka", "H1x"), P("Prioriteti iz novih paketa", "H2x")]
for item in [
"Uskladiti K=1 i K=1/2 te miješani član na istoj funkcijskoj normi prije uporabe jačeg Core komparatora.",
"Neovisno certificirati pune vremenske ograde M², F, χ¹(p), tlak, Fourierov rep i promjene reference.",
"Odvojeno recenzirati EXIT03 klasu A=.142; ne širiti rezultat na A=.2 ili proizvoljan ulaz.",
"Dohvatiti N96/N128 međupolja oko obrata, uz odvojene prostorne i vremenske provjere, te mjeriti iste potpisane tokove.",
"Za rep tražiti uniformni vremenski prag ili potpisanu triadnu ogradu; terminalni X_wP_w ne zatvara integral.",
"Za maksimum vrtloga pratiti konkurentne grane, Hessian i lokalni projekcijski ostatak kroz gusto vrijeme."
]: story.append(P("•  "+item))
story += [Spacer(1,4*mm), P("Core nadogradnja", "H2x"), P("Novi lyapunov_energy_budget daje racionalnu uvjetnu ogradu integrirane χ¹ pogreške iz istih panela. Osnovni provjerivač ostaje autoritativan za skalarni lanac; PDE ulazi i dalje zahtijevaju neovisnu validaciju. Ovim ciklusom nisu pokrenuti novi native Core ni nova 3DNS putanja.")]
story += [Rich("STATUS: globalna regularnost proizvoljnog glatkog ulaza na R³ — UNKNOWN. Nema novog admitted theorem.", "Callout")]
story += [Spacer(1,7*mm), P("Prethodna objedinjena sinteza 2.8 počinje odmah iza ove dopune i sačuvana je u cijelosti.", "Smallx")]

# 8. Filtered packet-energy and geometry findings newly supplied.
story += [PageBreak(), P("7. Filtrirana energija i geometrijski ostatak", "H1x")]
story += [P("FT31-N analizira postojeća polja FT31-J. Za Gaussov filtar v=ū, podmrežnu energiju kℓ, naprezanje τ, prijenos Π i disipaciju dℓ, bilanca glasi:")]
story += [Rich("∂t kℓ + ∇·J = Π − dℓ + r;    r = overline(u·R) − v·overline(R)", "Formula")]
story += [P("r je korekcija reziduala deklarirane Galerkinove reference. Uzorkovano r ne omeđuje intervalno odbačene modove. Na N=128, t=9.1, ℓ=.25, u 64 fiksne kocke po energijskim kvartilima, niski/visoki kvartil daju k=.221828/.299507, Π=.051457/.086722 i Tloc=−.016135/+.017728. Pri t=8.8 predznak lokalnog prijenosa obrće se. To su post hoc fiksne kocke, ne materijalne putanje.")]
story += [P("Oštri cilindrični Fourierov rep pri κ=4 ima pozitivan enstrofijski dotok u 24/24 uzorkovanih kombinacija, ali repna energija opada u 14/24. Gaussov filtar i oštra Fourierova projekcija nisu ista dekompozicija. Nema univerzalnog pravila lokalnog prigušenja.")]
story += [P("FT31-O rastavlja τ=ℓ²AAᵀ+E[r_g⊗r_g] i daje Hermiteovu disipaciju ε=(2ν/ℓ²)Σ(n≥2)n kₙ ≥4νkₒₛₜ/ℓ². Pri N=128,t=9.1,ℓ=.25 prostorni prosjeci pokrivaju 29.15%, 53.02% i 76.98% disipacije za m=1,4,12. Gruba izvedena gornja ograda Π−ε negativna je samo u .05288% mrežnih točaka, iako izravna veličina negativna u 71.562%; identitet je vrijedan, trenutna damping ograda preslaba.")]
story += [P("Filtrirano gibanje mijenja interpretaciju kvartila: Eulerove stope k_t iznose −.047999/−.017340, dok (∂t+ū·∇)k iznosi −.031672/−.034303. Raniji zaključak o 2.77 puta bržem pražnjenju niskoenergetskih fiksnih kocki ne vrijedi u filtriranom gibanju. To nisu putanje istih paketa.")]
story += [P("Geometrijski audit daje egzaktan racionalni toplinski kontraprimjer ρ′/ν=44064/21125>0 uz R′/ν=−36864/25<0 za ρ=R/P. Normalizirani ostatak može rasti dok se R smanjuje. Periodički skupovi N=96/128 pokazuju dodatno rezolucijsku osjetljivost; ne daju zakon za sva polja.")]
story += [table([
["Slučaj N=128", "R na t=8.8→9.5", "∫R′", "Viskozni doprinos"],
["Rez κ=8", "5734.38→6190.84", "+452.66", "−31833.86"],
["Rez κ=16", "2632.21→2897.70", "+263.79", "−18828.89"],
["Rez κ=24", "1037.83→1161.94", "+121.14", "−9088.33"],
], [30*mm, 48*mm, 34*mm, 46*mm])]
story += [Rich("Status: analitičke identitete uz njihove glatkoće/integrabilnost; numerički dijelovi su konačni, periodički i plivajuće točni.", "Callout"), PageBreak()]

# 9. Material label identity and refeeding controls.
story += [P("8. Materijalna energija, ponovna predaja i Core", "H1x")]
story += [P("Main nalaz FIELD-MATERIAL-ENERGY-LAW daje točnu zatvorenu bilancu za dovoljno glatko, neforsirano nestlačivo polje. Za materijalni skup V_s(t), E=∫V |u|²/2, fizički stres T=−pI+2νS, L=2ν∫V|S|² i potpisani izlaz Q=−∫∂V u·Tn:")]
story += [Rich("∂t E = −Q − L;   ∫₀ᵀQ dt = E(0) − E(T) − ∫₀ᵀL dt ≤ E(0)", "Formula")]
story += [P("To ograničava potpisani kumulativni neto izvoz, ne zbroj pozitivnih tokova niti broj povratnih predaja. Pritisak ostaje nelokalan; identitet ne daje konačnu brzinu fronta, zatvoreni zakon Q(E) ili ogradu gradijenta.")]
story += [P("Egzaktna shear kontrola na T³ ima opadajuću globalnu energiju, ali materijalni pojas |y|≤.1 prolazi kroz .096415 → .006267 → .010364 → .014331 → .008087. Korijeni približnih predznaka nisu intervalno certificirani. Pozitivan viskozitet ne sprječava lokalno ponovno napajanje.")]
story += [P("U periodičkim materijalnim pokusima N=48×24×24, 8192 čestice, T=4, P2 ima J>0 i J−D<0 u svih 81 uzoraka pri ν=.015,.03,.06; P1 gubi više energije. J je razmjena cijelog paketa s okolinom, ne tok P1→P2. Pri T=8 pojas 2–3 raste u svih 81 uzoraka za ν=.015; predznak J−D se uzorkovano obrće oko 7.3–7.4 za ν=.03 i 4.7–4.8 za ν=.06. Pojas 3–4 raste u svim uzorcima. Prostorna, vremenska i čestična konvergencija do T=8 nije zatvorena.")]
story += [P("Materijalni paketi koriste gradijentnu dekompoziciju J−D, a analitički zakon koristi fizički simetrični stres; tok i disipaciju treba uspoređivati u paru. Coreov novi skalarni Lyapunov budžet ne prima prostorno polje niti materijalne oznake.")]
story += [table([
["Core nadogradnja", "Uključeno", "Sljedeći analitički/inženjerski ulaz"],
["Racionalni chi¹ budžet", "Izračun A,B,J iz već prihvaćenih punih panela; korijeni zaokruženi prema gore.", "PDE provenijencija panela i neovisna aritmetička provjera."],
["Materijalna oznaka", "Nije još u skalarnoj jezgri.", "V,a,H,L,Q, zatvorena stresna ploha, potpisani povratni tok i pogreške kvadrature."],
["Filtrirani paket", "Nije još u skalarnoj jezgri.", "X′=ū, skala ℓ, rezidual r i provjera uz istu materijalnu oznaku."],
], [31*mm, 63*mm, 75*mm])]
story += [Spacer(1,4*mm), Rich("Nijedna od ovih dopuna ne dokazuje globalnu regularnost proizvoljnog glatkog ulaza na R³. Status ostaje UNKNOWN.", "Callout")]

# 10. Exact pressure-curvature identity and finite quadrature pilot.
story += [PageBreak(), P("10. Tlačna zakrivljenost kroz materijalni paket", "H1x")]
story += [P("Za paket mase m, središte X, srednju brzinu U, r=x−X, v=u−U, C=mean(v⊗r), Q=mean(r⊗r) i unutarnju energiju K, materijalna kinematika daje Q′=C+Cᵀ. Iz ∫v=0 i temeljnog teorema integrala:")]
story += [Rich("Wp = −∫V v·∇p = −∫V v·[∫₀¹ Hess p(X+s r) ds] r", "Formula")]
story += [P("Središnja aproksimacija Wc=−m Hess p(X):C=−m/2 Hess p(X):Q′ razdvaja izotropni i devijatorski Hessian. Točan ostatak jest Wp−Wc=−∫V v·[∇p(x)−∇p(X)−Hess p(X)r]. Cauchy daje |Wp−Wc|≤√(2K)||ostatak gradijenta tlaka||₂. Ako je Hessian Lipschitz s konstantom L po svim spojnicama, ostatak ≤(L/2)√(2K∫|r|⁴). Sama energija ne daje apriornu ogradu L, pa nema zaključka o stalnom predznaku tlaka.")]
story += [P("Četiri periodička Fourier–Galerkinova testa do T=2 koriste 8192 čestice u 128 početnih kocki, ν=.03 i mreže N48/N64. Na 248 aktivnih, naknadno odabranih uzoraka:")]
story += [table([
["Metoda", "Predznak točan", "Relativni zbroj |pogreške|"],
["Samo Hessian u središtu", "168/248", "13.1995 / 13.1407"],
["Simpson, 3 čvora", "220/248", ".657285 / .627429"],
["Simpson, 5 čvorova", "248/248", ".029050 / .021965"],
], [50*mm, 38*mm, 71*mm])]
story += [Spacer(1,3*mm), P("Na N64, zbroj Wp kroz 128 paketa=.0773288391, središnji dio=1.2542140515, ostatak=−1.1768852124. U paketu 25: Wp=.01181324584, izotropni dio=−.04992038746, devijatorski=+.34182645224, ostatak=−.28009281894; petotočkasta kvadratura daje .01189318656. Egzaktni split defect <3.5×10⁻¹⁶ i Cauchyjeva ograda prolazi u spremljenim uzorcima.")]
story += [P("Ovo je pressure-work dio jednadžbe unutarnje relativne energije K u stresnoj formi. Tlak je nelokalan; spojnice su prostorni segmenti, ne putanje ili tlakni valovi. Pilot nema nezavisnu PDE provjeru ni konvergenciju broja čestica/domena. Coreov sljedeći zasebni paket treba računati puni line integral i ostatak, uz fizički stres, Galerkin rezidual i pogreške kvadrature.")]
story += [Rich("Točan identitet daje dobru organizaciju mjerenja; petotočkasti numerički rezultat nije apriorna PDE ograda.", "Callout")]

# 11. Pair deformation identities and corrected geometric term.
story += [PageBreak(), P("11. Par čestica: deformacija i relativna energija", "H1x")]
story += [P("Za dvije različite materijalne čestice u glatkom nestlačivom toku postavimo r=x₂−x₁, v=u₂−u₁, ℓ=|r|, e=|v|²/2, q=e/ℓ² i σ=r·v/ℓ². Uz a=−δ∇p+νδΔu vrijede r′=v, v′=a i ℓ′=σℓ.")]
story += [Rich("e′ = v·a<br/>q′ = Pq + Vq − 2σq<br/>σ′ = 2q − 2σ² + Pσ + Vσ<br/>Pq = −v·δ∇p/ℓ²;  Vq = νv·δΔu/ℓ²", "Formula")]
story += [P("Iz prvih jednadžbi slijedi egzaktno (log q)′=(log e)′−2σ. Zato relativna energija para može padati dok se q, kvadrat usmjerenog diferencijskog gradijenta, povećava. q nije enstrofija ni puni gradijent; e nije ukupna energija fluida. Tlak i viskoznost ovise o cijelom polju pa se dinamika ne zatvara iz samih ℓ,e,σ.")]
story += [Rich("Ispravak: 2q−σ²=|v⊥|²/ℓ² ≥ 0, ali 2q−2σ²=(|v⊥|²−v∥²)/ℓ² može biti negativno. U N48 uzorku bio je negativan u 107/288 parova. Samo čisti poprečni geometrijski član nužno je nenegativan.", "Callout")]
story += [P("Materijalni parovi daju Galilejevski invariantnu reprezentaciju unutarnje energije: K=(1/(4m))∫∫|u(x)−u(y)|²dxdy=½∫|u−U|². Memorija deformacije zadovoljava F′=(∇u)F, det F=1, G=FᵀF; povučeni Laplaceov operator je divₐ(G⁻¹∇ₐ f̃), samo u početnim koordinatama.")]
story += [P("Na periodičkom N48 random pilotu do T=.8, globalni energetski defekt bio je 4.17×10⁻¹¹, RMS divergencije 2.35×10⁻¹⁶, max|det F−1| 1.25×10⁻⁹. Za par 65: ℓ .12→.05482 (−54.3%), e .005361→.003626 (−32.4%), q .3723→1.2067 (+224.1%). Geometrijska kompresija nadjačala je negativne tlačne i viskozne doprinose na tom intervalu; to nije singularnost ni konvergencijski dokaz.")]

# 12. Cumulative compression budget and renewal observations.
story += [PageBreak(), P("12. Kumulativni budžet parnih obnova", "H1x")]
story += [P("Za pozitivnu relativnu energiju, rubni identitet glasi:")]
story += [Rich("log[q(b)/q(a)] = log[e(b)/e(a)] − 2log[ℓ(b)/ℓ(a)]", "Formula")]
story += [P("Uvedimo C₊(T)=2∫₀ᵀmax(−σ,0)dt i C₋(T)=2∫₀ᵀmax(σ,0)dt. Tada C₊−C₋=−2log[ℓ(T)/ℓ(0)], a C₊+C₋=2∫|σ|dt. Za n disjunktnih razdoblja s q(bᵢ)/q(aᵢ)≥γ>1 i 0<e(bᵢ)≤e(aᵢ):")]
story += [Rich("n log γ + Σ log[e(aᵢ)/e(bᵢ)] ≤ Σ −2log[ℓ(bᵢ)/ℓ(aᵢ)] ≤ C₊(T)", "Formula")]
story += [P("Neto vraćanje razmaka na početnu vrijednost ne ograničava privremenu pozitivnu kompresiju. Za glatko polje σ=nᵀ(∫₀¹S(x₁+sr)ds)n i C₊≤2∫||S||∞,op dt. Supremum svih parova vezan je uz ||∇u||∞,op; konačan skup parova daje samo donju dijagnostičku procjenu. Globalna L² energija ne daje apriornu ogradu C₊.")]
story += [table([
["Periodički rezultati, T=4, ν=.03", "Opažanje", "Granica"],
["Random N48", "190 pragovnih obnova; 13 parova s ≥2; globalna energija pala oko 47.9%.", "288 parova, 81 uzorak; ne iscrpljuje prostor parova."],
["Taylor–Green N48", "247 obnova; par 180 ima vrhove q=1.45393/1.33591 uz e=.70520/.39984.", "C₊(4)=2.02483; integrali numerički, ne intervalno ograđeni."],
], [39*mm, 66*mm, 60*mm])]
story += [Spacer(1,3*mm), Rich("Zaključak za Core: implementirati parni proračun samo kao označenu dijagnostiku ili uz certificirane intervalne panele; uzorak nikad nije gornja ograda ||∇u||∞. Ključna matematička praznina ostaje apriorna kontrola C₊ do svakog konačnog vremena. Periodički obnovljeni q-vrhovi nisu dokaz beskonačnih obnova ni singularnosti.", "Callout")]

# 13. Vorticity stretching and pressure-sign counterexamples.
story += [PageBreak(), P("13. Istezanje vrtložnosti i predznak tlaka", "H1x")]
story += [P("Za A=∇u, S=sym A, Ω=skew A, ω=curl u i H=Hess p vrijede DₜA=−A²−H+νΔA te Dₜω=Sω+νΔω; Ωω=0. Za J=ω·Sω dobivamo:")]
story += [Rich("DₜJ = |Sω|² − ω·Hω + ν(2Δω·Sω + ω·ΔS)", "Formula")]
story += [P("Na glatkom periodičkom ili dovoljno brzo opadajućem polju I=∫J zadovoljava I′=Aₛ+Bₚ+νV, pri čemu Aₛ=∫|Sω|²≥0, Bₚ=−∫ω·Hω, a V=∫(2Δω·Sω+ω·ΔS). Ni tlakni član Bₚ ni viskozni kanal V nemaju ovim identitetom određen negativan predznak. Enstrofija Z=∫|ω|²/2 ima Z′=I−νP, P=∫|∇ω|², dok ukupna energija opada E′=−2νZ.")]
story += [table([
["Egzaktan periodički primjer", "Aₛ / volumen", "Bₚ / volumen"],
["Konfiguracija 1", "60", "+176/5"],
["Konfiguracija 2", "56", "−128/3"],
], [63*mm, 47*mm, 55*mm])]
story += [Spacer(1,3*mm), P("Koeficijenti su izračunani točno preko racionalnih Fourierovih koeficijenata; neovisna N24 FFT kvadratura odstupa manje od 5×10⁻¹⁴. Cutoff argument prenosi oba predznaka na glatka, konačnoenergijska bezdivergencijska početna polja na R³. To je predznak funkcionala, ne R³ DNS, kvantitativna ograda ili dokaz regularnosti; nezavisna matematička recenzija lokalizacije još nije provedena.")]
story += [P("Kratka puna Galerkinova kampanja (T=.5, N24–40) pokazuje konvergenciju bilancnih defekata pod kontroliranim promjenama, ne pogrešku cijelog PDE rješenja. Sken 160 početnih polja dao je 84 pozitivna i 76 negativna Bₚ, ali uzorak nije statistička klasifikacija svih tokova.")]
story += [Rich("Coreov sljedeći most: pratiti potpisane Aₛ, Bₚ i νV te kontrolirati ∫[b]₊dt za b=(I−νP)/(2Z). Bez apriorne ograde tog pozitivnog dijela enstrofijski rast nije zatvoren. Nikad ne pretpostavljati da tlak ili lokalni viskozni doprinos uvijek smanjuju koncentraciju.", "Callout")]

# 14. Fixed-modal-energy feeding capacity and phase evolution.
story += [PageBreak(), P("14. Kapacitet i održivost napajanja sitnih skala", "H1x")]
story += [P("Za l=P_<K u, h=P_≥K u, f=−P_≥K Leray(l·∇l), J=⟨h,f⟩, H=−⟨h,(h·∇)l⟩, G_h=||∇h||² i D=νG_h, puna periodička Fourier–Galerkinova bilanca jest:")]
story += [Rich("E_h′ = J + H − D", "Formula")]
story += [P("Izravni izvor J ima kapacitete J≤||(-Δ)⁻¹ᐟ²f||₂√G_h i J≤||h||₂||f||₂. Prva granica je oštra kad se f i G_h fiksiraju, ali ne ograničava nužno J+H jer nelinearni H također ovisi o h. U 104 spremljena para polje/prag kapacitet je nadmašio izmjereni D−H; N48 omjeri integriranog kapaciteta/D za K=4,8,12,16,20 bili su 4.568, 3.415, 3.468, 3.894, 4.187, uz iskorištenje J/kapacitet .082, .115, .171, .213, .226.")]
story += [table([
["N48, K", "Kapacitet/D", "J/kapacitet", "Prirodno (J+H)/D", "Faza (J+H)/D"],
["4", "4.5677", ".0821", ".9199", "1.0315"],
["8", "3.4153", ".1151", ".9322", ".9642"],
["12", "3.4677", ".1709", ".9868", "1.4107"],
["16", "3.8940", ".2127", ".9932", "1.9631"],
["20", "4.1869", ".2265", ".9845", "2.3076"],
], [24*mm, 31*mm, 31*mm, 43*mm, 43*mm])]
story += [Spacer(1,3*mm), P("U svih 104 presjeka J+H>D u 28 prirodnih stanja, 79 fazno rekonstruiranih i 94 stanja s fazom i polarizacijom. Fazne rekonstrukcije čuvaju l i modalne energije h, ali nisu vremenske putanje. U četiri završene kratke uparene evolucije, N48/K16 fazni omjer dotoka/disipacije promijenio se 2.0166→.8977, a omjer repnih energija dosegnuo 1.1092 i vratio se na .9993. Ukupna disipacija bila je .0440248 u faznoj kontroli prema .0443018 u prirodnoj; prolazni dotok nije povećao integriranu disipaciju. Pri N48/K12 krajnji omjer repne energije .9541 potvrđen je na dva vremenska koraka, dok N32/K12 daje suprotan znak 1.0927.")]
story += [Rich("Nužan novi most je ograda brzine promjene modalnog smjera nₖ=ûₖ/|ûₖ|: nₖ′=(N̂ₖ−nₖ Re(nₖ*·N̂ₖ))/|ûₖ|. Toplinska disipacija sama mijenja amplitudu, a nelinearnost i amplitudu i smjer. Treba ograničiti održavanje fazne korelacije kroz sve skale. Kapacitet nije dokaz trajnog gašenja; uzorci ostaju periodički, a prostor­na konvergencija nije zatvorena.", "Callout")]

# 15. Normalized enstrophy growth and scale-invariant turn variable.
story += [PageBreak(), P("15. Normalizirani enstrofijski rast i obrat", "H1x")]
story += [P("Neka su G=∫|ω|², I=∫ω·Sω, P=∫|∇ω|², Q=∫|Δω|², qZ=I/G, κ=P/G i b=qZ−νκ=G′/(2G). Uz Aₛ, Bₚ i V iz odjeljka 13, diferencirani sustav glasi:")]
story += [Rich("G′=2(I−νP)       I′=Aₛ+Bₚ+νV       P′=2R−2νQ<br/>qZ′=(Aₛ+Bₚ+νV)/G−2bqZ<br/>κ′=2R/G−2νQ/G−2bκ<br/>b′=(Aₛ+Bₚ+νV−2νR+2ν²Q)/G−2b²", "Formula")]
story += [P("R=Σⱼ∫∂ⱼω·[∂ⱼ(Sω)−(∂ⱼu·∇)ω]dx. Na b=0 predznak b′ određuje puni brojnik; to nije zatvorena Riccatijeva ograda. Za G,κ>0, χ=qZ/(νκ) i dτ=νκdt daju skalno nepromjenjivu vezu:")]
story += [Rich("d log G/dτ = 2(χturn−1)       ∫[b]₊dt = ∫[χturn−1]₊dτ", "Formula")]
story += [P("Za N40 seed0, ν=.03, b prelazi −→+ pri .336131 pa +→− pri 1.957381 (N32: 1.957388). Pri prvom obratu qZ=.1803815=νκ; qZ′≈−.00323, (νκ)′≈+.06610 i b′≈−.06934. Za N40 seed17, ν=.035, obrat +→− je pri .722686 (N32: .722654); qZ≈.328761 još raste .05751, ali νκ raste .34647 jače pa b′≈−.28906.")]
story += [table([
["Prijelaz", "Vrijeme N40", "Uparena N32", "Tumačenje"],
["Seed0, ν=.03: −→+", ".336131", ".336131", "Početni porast b."],
["Seed0, ν=.03: +→−", "1.957381", "1.957388", "Viskozni omjer naraste brže."],
["Seed17, ν=.035: −→+", ".270808", ".270808", "Bliski vremenski koraci."],
["Seed17, ν=.035: +→−", ".722686", ".722654", "qZ još raste, ali sporije od νκ."],
], [41*mm, 27*mm, 27*mm, 55*mm])]
story += [Spacer(1,3*mm), Rich("Pozor na notaciju: parni q=e/ℓ² ima dimenziju T⁻²; qZ=I/G je istezanje enstrofije s dimenzijom T⁻¹. To su različite veličine. Izvorni nalaz koristi χ i za omjer qZ/(νκ), ali Core već ima χˢ za kritične funkcijske norme; ovdje zato pišemo χturn. Obrati su linearno interpolirani iz uzoraka svakih .05, bez intervalnog certifikata. Fourier–Galerkinovi testovi su na T³; nijedan ne daje R³ simulaciju ni a priori ogradu ∫[χturn−1]₊dτ.", "Callout")]

doc.build(story, onFirstPage=footer, onLaterPages=footer)

writer=PdfWriter()
for page in PdfReader(str(DRAFT)).pages:
    writer.add_page(page)
for page in PdfReader(str(OLD)).pages:
    writer.add_page(page)
writer.add_metadata({
    "/Title": "DRNAS — Objedinjena sinteza teorije fluida 2.9",
    "/Author": "DRNAS-GENESIS | Frane Drnas",
    "/Subject": "EXIT04: integrirana dopuna plus cjelovita sinteza 2.8; 15 stranica nove sinteze",
    "/Keywords": "Navier-Stokes, conditional estimates, R3 unknown, DRNAS"
})
with OUT.open("wb") as f:
    writer.write(f)
DRAFT.unlink(missing_ok=True)
print(OUT)
