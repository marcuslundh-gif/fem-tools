# Projektstandard för FEM-beräkningar

Version 6.2, 2026-12-14. Ägare: Marcus Lundh.

Master: denna fil i GitHub-repot `fem-tools` (`docs/projektstandard.md`). Kopia i Google Drive-mappen "Projektstandard för FEM-beräkningar" synkas efter varje godkänd ändring.

## Revisionslogg

| Version | Datum | Ändring |
| :--- | :--- | :--- |
| 1.0 | 2026-11-12 | Första version: enheter, två material, randvillkor, acceptanskriterier. |
| 2.0 | 2026-11-17 | Säkerhetsfaktor flyttad till projektblad per projekt. Materialdata tjockleksberoende och med HAZ. Nya avsnitt: meshning, lösare och prestanda, verifiering, utmattning/egenfrekvens/knäckning, verktygsregister, erfarenhetsbank och revisionsprocess. RBE2/RBE3 översatt till scikit-fem. |
| 3.0 | 2026-11-19 | Rapportkrav skärpta: lastskiss med randvillkor först i rapporten, obligatoriska resultatbilder (deformation, spänning, snitt, konvergens) med förklarande bildtext. Detaljerade krav flyttade till skillen fem-rapport, standarden har kärnreglerna. |
| 3.1 | 2026-11-19 | femtools.report 1.1.0 verifierad och införd i verktygsregistret (öppen punkt stängd). Ny erfarenhetspost om apt-get update. |
| 3.2 | 2026-11-19 | Värmeutvidgning α införd för alla material. Nya material med typvärden (ej minimivärden): PA12 SLS (EOS PA 2200), PA12 GB SLS (EOS PA 3200 GF), PA12 MJF (HP 3D HR PA 12), Alumide. Värden kontrollerade mot EOS, HP, Materialise och 3D Systems. |
| 4.0 | 2026-11-26 | Master flyttad till GitHub-repot fem-tools så att alla agenter (Claude Code i molnet, lokalt och på jobbet) kör samma regler. claude.ai-specifika delar borttagna (2 kärnor/7 GB, kör klart inom svaret, synk till claude.ai-projektet). Verktygsregistret flyttat till `docs/verifiering.md` och rättat mot koden. Materialdata maskinläsbar i `femtools/materials.json`. Projektblad med stoppkontroll (`femtools.projektblad`). Regel för ANTAGET förtydligad, resonansmarginal 20 % även i skillen, sekretessregel för publikt repo. Revision via pull request. |
| 4.1 | 2026-11-26 | Nya material: 1.4301 (rör, plattstång kapad och varmvalsad) och 42CrMo4+QT. Nya erfarenhetsposter: minnestak för kompakta solidmodeller, randfrihetsgrader vid summering av laster, solida rör i CAD, singulär topp i svetsrot och linjäriserad hot-spot. Regel: lastskiss och projektblad före beräkning gäller även handräkning och tippning. |
| 4.2 | 2026-11-26 | femtools 1.3.0: `static_ext` (tryck, egenvikt, rotation, termisk last, randvillkor per komponent) `heat`/`heat_transient` (värmeledning med fast temperatur, flöde, konvektion, värmekälla) `buckling` (linjär knäckning, geometrisk styvhet från förspänningen), `flow` (laminär Stokes/Navier-Stokes, Taylor-Hood) `openfoam` (turbulent CFD med OpenFOAM, k-ω SST) och `webreport` (interaktiv HTML-rapport som komplement till PDF). Verifierade mot Lamé, roterande rör, hängande stång, rör med konvektion, Timoshenkos termiska rörspänning, inspänd stång, transient platta, Euler-pelare fall 1 och 3, Kovasznay, Hagen-Poiseuille och turbulent rör mot Colebrook; se `docs/verifiering.md`. Bygger på 4.1 (PR #2). |
| 4.3 | 2026-11-26 | Erfarenheter från ett fall med STEP från Fusion 360, termik, superponerade lastfall och CFD i OpenFOAM: STEP-enhet, gmsh-fel på periodiska ytor, STEP → OpenFOAM-nät, efterbehandling utan surfaceFieldValue, minnestak och konvergens med liten nätkvot, AMG-prestanda. 1.4301 rör med temperaturberoende Rp0,2, λ och c_p i `materials.json`. Bygger på 4.2 (PR #3). |
| 5.0 | 2026-11-27 | Nya regler: betraktarvy framifrån för alla vyer (3D-visare, lastskiss, resultatbilder, CAD-vyer och skisser) med framsidan i projektbladet (`betraktarvy`, krävs av `projektblad.check` från 5.0); interaktiv 3D-visare (`femtools.webreport`) är standardleverans i varje beräkning, med CFD-fält när CFD ingår; CFD kräver nätstudie med minst två nät och sparat nät. femtools 1.4.0: `webreport` med betraktarvy, snittplan och CFD-lager (`flow`, `slice_tets`, `streamlines`), `openfoam.read_case`. |
| 5.1 | 2026-11-27 | femtools 1.5.0: `shell` (tunnväggiga rotationsskal i CalculiX, S8R, icke-linjär kollaps med NLGEOM och plasticitet, Koiter-imperfektion), `webreport.surface` (skalytor), typvärden för metaller i `material()`. Nya material: AA3104-H19 och AA5182-H48 (burkplåt). CalculiX med MKL Pardiso (`tools/build_ccx_pardiso.sh`). Erfarenheter från knäckning av tunt skal: `*BUCKLE` med S8R ger falska moder, falsens hårnål kräver grovt nät, SPOOLES långsam. Tillägg 2026-11-28: strukturerat nät med S8R och krav på fallande gren för skalkollaps, `orient()` för normalernas riktning, reaktion i alla upplag för olinjära körningar, ingen Richardson när kollapsformen byter plats. |
| 5.2 | 2026-11-28 | femtools 1.6.0: `heat_transient_coupled` (transient värmeledning med tids- och temperaturberoende konvektion, lokalt linjariserad strålning och en klumpad nod, t.ex. välblandad vätska, kopplad via ränder; energibalans per körning) och `webreport.transient` (tidsreglage med fast färgskala och kurvdiagram). Verifierade mot exakt tvånodslösning och ODE med strålning; se `docs/verifiering.md`. Nya erfarenhetsposter: minnesläcka i pypardiso vid omfaktorisering i tidsloop, tidssteg vid kallstart av tunna väggar, avdunstning från öppen vätskeyta, termiska fall i projektbladet, gmsh i WSL utan sudo. |
| 5.3 | 2026-11-28 | femtools 1.6.1: `setup(occ_fix=False)` och `mesh_step(occ_fix=False)` stänger av gmsh OCC-reparationen. Meshning: gmsh-volymen jämförs med CAD-volymen direkt efter import, och OCC-reparationen stängs av när den ändrar soliden (svepta kroppar). Nya erfarenhetsposter: OCC-reparation som förstör svepta kroppar, parametrisk CAD för kärl med givet volymkrav, randklassning av koniska väggar. |
| 5.5 | 2026-12-03 | femtools 1.6.2: `static` summerade reaktionen fel (R ≈ 0) när låsta DOF gavs som ndarray; rättat och kontrollerat i verify. Randvillkor: på symmetriplan låses bara normalkomponenten. Nya material PLA och PETG (Bambu Lab Basic, FDM) samt Prusament PETG med typvärden; Prusament anger sträckgräns (47 MPa) och skiktvidhäftning (18 MPa) i stället för Z-dragprov. Erfarenheter från snäppklack i FDM-plast. |
| 5.4 | 2026-11-30 | Nytt material: rostfritt 1.4404 (rör och plåt), minimivärden enligt EN 10088-2 via thyssenkrupp och DEW, med temperaturberoende Rp0,2, λ och c_p i `materials.json`. Verifiering: konvergens bedöms mot HXT-nätens spridning; öppna profiler kontrolleras för vridning. Egenfrekvens: påtvingat svar när 20 %-marginalen inte kan nås. Erfarenheter om balkmodell ur STEP. |
| 6.0 | 2026-12-10 | Nya regler och kriterier: last på hålyta normaliseras med verklig area och pålagd kraft kontrolleras mot avsedd i varje körning; ränder väljs med geometri och kontrolleras mot CAD-area; skruvförband med växlande tvärlast ska vara friktionsbärande (glidkontroll enligt VDI 2230); vibrationsgräns efter maskinstorlek (ISO 10816-1 klass I upp till 15 kW, ISO 20816-3 över); öppna profiler som konsoler kontrolleras med snitt genom tjockleken. Vyer av stora STEP-sammanställningar trianguleras med OCP. 3D-visaren visar först ett von Mises-fält kapat vid Rp0,2 när modellen har singulära toppar. Erfarenhetsposter från ett momentstöd med öppen profil. |
| 6.2 | 2026-12-14 | femtools 1.7.0: `impact` (kvasistatisk krock och intryckning i CalculiX: STEP-solider C3D10 mot stel platta eller halvsfär, kontakt, NLGEOM, plasticitet, kraft–förskjutning–energi), verifierad mot Hertz. Nya material: ASA FDM (Polymaker PolyLite ASA), PC (Covestro Makrolon 2405) och PE-HD med temperatur- och töjningshastighetsmodell (Amjadi & Fatemi 2020); brottöjning i `materials.json`. Nya regler: krock och intryckning (Acceptanskriterier), fri vattenyta med interFoam (CFD). Erfarenhetsposter från krock av plastskrov och fri yta runt en liten flytande farkost. `webreport`: kamerans djupintervall efter modellens storlek (z-fighting i stora modeller). |

## Användning

Standarden gäller alla FEM- och hållfasthetsberäkningar som görs med femtools, oavsett miljö: Claude Code i molnet, lokalt och agenten på jobbet. Arbetsgången står i skillen fem-berakning, rapportkraven i skillen fem-rapport och den praktiska uppstarten i `CLAUDE.md`. Projektspecifika värden (säkerhetsfaktorer, lastfall, krav) står i projektbladet för varje beräkningsfall, inte här. Om projektbladet och standarden säger olika gäller projektbladet för just det projektet. Standarden revideras enligt avsnittet Revisionsprocess.

Sekretess: repot är publikt. Här ligger bara regler, verktyg, generiska verifieringsfall och generiska lärdomar. Projektblad, laster, STEP-filer, resultat och rapporter från kund- eller jobbprojekt läggs aldrig i repot, utan i projektets mapp på Drive (Kunddata/ när det är kunddata) eller i Claude.

## Enhetssystem

All beräkning och redovisning sker i mm, N, MPa, ton, s. Densitet anges i ton/mm³, vilket ger egenfrekvenser direkt i Hz. Kontrollera STEP-filens enhet mot bounding box innan meshning.

## Projektblad (per projekt)

Varje beräkningsfall har ett projektblad, `inputs.json` i fallmappen (utanför repot, se Rapport och spårbarhet), som fylls i innan modellering. Mall: `mallar/projektblad.json`. Skripten läser projektbladet med `femtools.projektblad.load()`, som stoppar om säkerhetsfaktorer, lastfall eller material saknas. Saknas ett värde ska agenten fråga.

Projektbladet gäller hela beräkningsfallet, även handräkningar, tippning och egenfrekvenser utanför FEM. Laster som bara används i en handräkning (till exempel personlast mot en bänk) får inte antas utan att stå i projektbladet.

Vad som får antas:

- Aldrig: laster, lastfall, säkerhetsfaktorer, material, upplag. Fråga.
- Får antas konservativt och märkas [ANTAGET]: geometridetaljer utanför utvärderingsområdet (radier, fasningar), friktionstal, imperfektioner, ytfinhet för utmattning. Antagandet listas i rapporten med påverkan på resultatet.

| Parameter | Exempel | Kommentar |
| :--- | :--- | :--- |
| SF mot sträckgräns, SF_y | 1,5 | Bestäms per projekt. |
| SF mot brott, SF_u | 2,0 | Bestäms per projekt, används om relevant. |
| SF mot utmattning, SF_f | 1,35 | Eller partialkoefficient enligt tillämplig standard. |
| SF mot knäckning, SF_b | 3,0 | Gäller linjär buckling-faktor. |
| Deformationskrav | L/300 | Anges med referenslängd L och vilken punkt som utvärderas. |
| Lastfall och lastfaktorer | drift, prov, olycka | Varje lastfall med storlek, riktning, angreppsyta och källa. |
| Livslängd och lastcykler | 10⁶ cykler | Krävs för utmattningsbedömning. |
| Drivfrekvenser | 10 rpm, 50 Hz | Krävs för egenfrekvensbedömning. |
| Temperatur och miljö | 20 °C, inomhus | Påverkar materialdata och korrosion. |
| Tillämplig standard | EN 1993, EN 1999, IIW, kundkrav | Styr partialkoefficienter och utmattningsklasser. |

## Materialdata

### Minimivärden (metaller)

Maskinläsbar master för alla materialvärden: `femtools/materials.json` (läses med `femtools.material(namn, t)`). Tabellerna nedan är en läsbar sammanställning. Ändras ett värde ändras båda i samma pull request; `python -m femtools.verify` kontrollerar att JSON-filen är komplett.

Värden är minimivärden enligt angiven standard. Använd materialcertifikat när det finns. Nytt material läggs till med källa, kontrollerat mot tillverkarens datablad och minst en annan tillverkare.

| Material | Standard och produkt | Tjocklek t [mm] | E [MPa] | ν [-] | Rp0,2 / ReH [MPa] | Rm [MPa] | ρ [ton/mm³] | α [1/K] |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| Stål S355 | EN 10025-2 | t ≤ 16 | 210 000 | 0,30 | 355 | 470–630 | 7,85e-9 | 1,2e-5 |
| Stål S355 | EN 10025-2 | 16 < t ≤ 40 | 210 000 | 0,30 | 345 | 470–630 | 7,85e-9 | 1,2e-5 |
| Stål S355 | EN 10025-2 | 40 < t ≤ 63 | 210 000 | 0,30 | 335 | 470–630 | 7,85e-9 | 1,2e-5 |
| Alu 6082-T6 | EN 1999-1-1 tab 3.2b, strängpressat | t ≤ 5 | 70 000 | 0,33 | 250 | 290 | 2,70e-9 | 2,3e-5 |
| Alu 6082-T6 | EN 1999-1-1 tab 3.2b, strängpressat | 5 < t ≤ 15 | 70 000 | 0,33 | 260 | 310 | 2,70e-9 | 2,3e-5 |
| Alu 6082-T6, svetspåverkad zon (HAZ) | EN 1999-1-1 tab 3.2b, MIG, t ≤ 15 | t ≤ 15 | 70 000 | 0,33 | 125 | 185 | 2,70e-9 | 2,3e-5 |
| Rostfritt 1.4301, rör | Tibnor Rostfria konstruktionsrör | t ≤ 8 | 200 000\* | 0,30\* | 210 | 520–720 | 7,9e-9\* | 1,6e-5\* |
| Rostfritt 1.4301, plattstång kapad från plåt | Tibnor 1.4301/1.4307 | 3 ≤ t ≤ 12 | 200 000\* | 0,30\* | 210 | 520–720 | 7,9e-9\* | 1,6e-5\* |
| Rostfritt 1.4301, plattstång varmvalsad | Tibnor 1.4301/1.4307 | 8 ≤ t ≤ 25 | 200 000\* | 0,30\* | 190 | 500–700 | 7,9e-9\* | 1,6e-5\* |
| Rostfritt 1.4404, rör (H-band, konservativt) | EN 10088-2 via thyssenkrupp/DEW 1.4404 | t ≤ 8 | 200 000 | 0,30\* | 220 | 530–680 | 8,0e-9 | 1,6e-5 |
| Rostfritt 1.4404, plåt (P) | EN 10088-2 via thyssenkrupp/DEW 1.4404 | t ≤ 75 | 200 000 | 0,30\* | 220 | 520–670 | 8,0e-9 | 1,6e-5 |
| 42CrMo4+QT, rund (t = diameter) | Swiss Steel, EN ISO 683-2 | 16 < d ≤ 40 | 210 000\* | 0,30\* | 750 | 1 000–1 200 | 7,85e-9\* | 1,2e-5\* |
| 42CrMo4+QT, rund (t = diameter) | Swiss Steel, EN ISO 683-2 | 40 < d ≤ 80 | 210 000\* | 0,30\* | 650 | 900–1 100 | 7,85e-9\* | 1,2e-5\* |

\* ANTAGET: typvärden enligt EN 10088-1 respektive allmän stållitteratur, inte kontrollerade mot källa. Kontrollera innan de används i en termisk analys eller egenfrekvensberäkning med liten marginal. Härdat och anlöpt stål: dimensionerande diameter är ämnets, inte den färdiga detaljens (en axel med fläns Ø140 svarvas ur ett grövre ämne).

α för stål enligt EN 1993-1-1 avsnitt 3.2.6, för aluminium enligt EN 1999-1-1 avsnitt 3.2.5.

Version 1.0 angav 6082-T6 med 260/310 MPa utan tjockleksgräns. För väggar under 5 mm gäller 250/290 MPa. Svetsade aluminiumdetaljer utvärderas alltid med HAZ-värden inom HAZ-zonen.

### Typvärden (3D-printade polymerer)

TYPVÄRDE: leverantörens medelvärden, inte minimivärden. Rapporten ska ange att typvärden använts. Ingen sträckgräns anges av tillverkarna: utvärdera mot Rm med säkerhetsfaktor enligt projektbladet. Använd Z-värdet när lastriktningen mot byggriktningen är okänd. Värden markerade \* är ANTAGET (saknas i tillverkarens datablad). α gäller rumstemperatur och ökar över cirka 50 °C.

| Material | Källa | E XY / Z [MPa] | ν [-] | Rm XY / Z [MPa] | ρ [ton/mm³] | α [1/K] |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| PA12 SLS (EOS PA 2200) | EOS Material Data Sheet PA 2200 Balance; α: EOS Product information PA 2200 (ISO 11359) | 1 650 / 1 650 | 0,35\* | 48 / 42 | 9,30e-10 | 1,09e-4 |
| PA12 GB SLS (EOS PA 3200 GF, 40 vikt-% glaskulor) | EOS Material Data Sheet PA 3200 GF | 3 200 / 2 500 | 0,32\* | 51 / 47 | 1,22e-9 | 9,0e-5\* |
| PA12 MJF (HP 3D HR PA 12) | HP datablad HP 3D HR PA 12 | 1 700 / 1 800 | 0,35\* | 48 / 48 | 1,01e-9 | 1,1e-4\* |
| Alumide (EOS PA12-Al, 50 vikt-% Al) | EOS Alumide; Materialise PA-AF | 3 800 / 3 200 | 0,34\* | 48 / 40 | 1,36e-9 | 8,5e-5\* |
| PLA FDM (Bambu PLA Basic) | Bambu Lab TDS PLA Basic V2.0 (ISO 527, 100 % fyllnad, glödgad) | 2 680 / 2 160 | 0,35\* | 39 / 35 | 1,24e-9 | 6,8e-5\* |
| PETG FDM (Bambu PETG Basic) | Bambu Lab TDS PETG Basic V2.0 (ISO 527, 100 % fyllnad, glödgad) | 1 460 / 1 120 | 0,38\* | 48 / 39 | 1,25e-9 | 6,8e-5\* |
| PETG FDM (Prusament PETG) | Prusament PETG TDS v1.1 (ISO 527-1, utskrivna provstavar 0,20 mm, 100 % fyllnad); Z = skiktvidhäftning | 1 500 / 1 500\* | 0,38\* | 47 / 18 | 1,27e-9 | 6,8e-5\* |
| ASA FDM (Polymaker PolyLite ASA) | Polymaker PolyLite ASA TDS EN V5.4 (ISO 527, 100 % fyllnad, kammare 90 °C); brottöjning XY 6,7 / Z 1,65 % | 2 379 / 1 965 | 0,35\* | 43,8 / 32 | 1,13e-9 | saknas |

Kontroll mot andra tillverkare (2026-11-19): Materialise PA12 SLS 1 650 MPa / 48 MPa, 3D Systems DuraForm ProX PA 1 770 / 47 MPa, Materialise PA-GF 3 200 / 51 MPa, Materialise PA-AF 3 800 / 48 MPa. α för Alumide uppskattad med blandningsregel (cirka 27 vol-% Al) och måste ligga mellan aluminium (2,3e-5) och PA12 (1,1e-4); 3D Systems DuraForm ProX AF+ anger 1,45e-4 för 0–145 °C. Termiska analyser med Alumide kräver mätt värde eller känslighetsstudie.


### Typvärden (formsprutade, extruderade och pressade polymerer)

TYPVÄRDE som ovan, isotropa. Kvaliteten i databladet ska vara samma tillverkningsform som detaljen (formsprutad, extruderad eller pressad); annars är värdet ANTAGET och märks så. Brottöjning A står i `materials.json` (A_xy, A_z) och används när projektbladet anger ett töjningskriterium, till exempel vid krock. PE-HD har en modell för temperatur och töjningshastighet: `material("PE-HD (Amjadi & Fatemi 2020, pressad)", T=-10, epsdot=6e-4)`.

| Material | Källa | E [MPa] | ν [-] | Sträckgräns / Rm [MPa] | A [%] | ρ [ton/mm³] | α [1/K] |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| PC (Covestro Makrolon 2405) | Covestro ISO-datablad 2015-09-01, ISO 527 | 2 400 | 0,38\* | 65 (vid 6,0 %) / 65 | > 50 | 1,20e-9 | 6,5e-5 |
| PE-HD (Amjadi & Fatemi 2020, pressad) | Polymers 12 (2020) 1857, tabell 1; vid 23 °C och 6e-4 1/s | 1 054 (−10 °C 1 921, 50 °C 523) | 0,42\* | Sy 7,5 / Su 20,0 | – | 9,5e-10\* | saknas |

PE-HD-modellen: X = D + C·log10(ε̇) + B·T + A·T² (T i °C, ε̇ i 1/s), giltig −40…82 °C och 6e-4…6e-2 1/s. Artikeln anger inte logaritmens bas; log10 ger Su 20 MPa vid 23 °C, i nivå med datablad, ln ger orimliga 13 MPa. Sy i artikeln är en proportionalitetsgräns, inte databladets sträckgräns.

### Typvärden (metaller)

TYPVÄRDE även för metall när bara uppmätta värden finns (t.ex. tunn burkplåt utan EN-minimivärde i tjockleken). `material()` returnerar `typ` = TYPVARDE; rapporten anger det och kollapslasten redovisas med spridning från känslighetsstudie.

| Material | Källa | t [mm] | E [MPa] | ν [-] | Rp0,2 [MPa] | Rm [MPa] | ρ [ton/mm³] |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| AA3104-H19 (burkkropp) | Wędrychowicz m.fl. 2023 (dragprov, typvärde); Steelforce/Signi | 0–0,5 | 69 000 | 0,33 | 293 | 328 | 2,72e-9 |
| AA5182-H48 (burklock) | Steelforce (minimivärden), E/ν/ρ ANTAGET | 0–0,5 | 70 000 | 0,33 | 329 | 370 | 2,65e-9 |

## Randvillkor

- Undvik helt stumma inspänningar (alla 6 DOF låsta) om det inte motsvarar en faktisk fastsvetsning i mycket styv struktur.
- Lås exakt de stelkroppsrörelser som krävs (6 i 3D) och kontrollera via reaktionskrafterna.
- Skruvhål: fördela lasten realistiskt. I kommersiell FEM används RBE2 eller RBE3. I scikit-fem gäller motsvarande: lasten läggs som tryck eller skjuvning på bricka- eller anliggningsytan (RBE3-motsvarighet), och upplag modelleras som låsning av ringytan under brickan eller skruvskallen, inte hela hålets mantelyta (RBE2-motsvarighet).
- Last på hålyta (tapp eller bult mot halvcylinder): traktion = F / verklig area av den lastade ytan, för en halvcylinder π·r·L, inte den projicerade 2·r·L. Summera pålagd kraft ur lastvektorn och kontrollera mot avsedd kraft i varje körning (|ΣF − F| < 0,1 %, assert i skriptet). Jämviktskontrollen avslöjar inte fel last, eftersom reaktionen följer den pålagda.
- Ränder väljs med geometri: normal, läge och utsträckning (till exempel x- och z-intervall), inte bara facettens mittpunkt i ett plan, eftersom andra delar kan ha ytor i samma plan. Kontrollera låsta och lastade ytors area mot CAD.
- Förspända skruvförband utvärderas enligt VDI 2230. FEM används för klämlängdens styvhet och lastfördelning. Skruvförband som för växlande tvärlast (till exempel momentstöd) ska vara friktionsbärande: F_K,erf = SF·F_Q/µ + F_A ≤ F_M,min = F_M,zul/α_A, med tvärkraften per skruv ur skruvgruppens polära tröghetsmoment. µ och α_A märks ANTAGET om de saknas. FAT-klasser för skruvförband utan förspänning gäller inte vid lastväxling.
- Osäker inspänning räknas i båda gränsfallen (ledad och fast). Rapportera vilket som är konservativt för den utvärderade storheten.
- Symmetriplan: lås bara normalkomponenten (t.ex. Ux på x = 0). Tangentiella stelkroppsrörelser låses i en enda nod. Låsning av tangentiell förskjutning på hela planet hindrar tvärkontraktionen och ger en falsk topp som växer med nätet.
- Utnyttja symmetriplan när geometri, last och randvillkor är symmetriska. Symmetri får inte användas för egenfrekvenser utan att antisymmetriska moder hanteras.
- Kontakt modelleras bara när den avgör resultatet. Annars Hertz analytiskt eller förenklad lastöverföring.
- Lastskissen (se Rapport och spårbarhet) ritas och granskas mot projektbladet innan lösning. Stämmer den inte löses inget.

## Meshning

Standardinställningar i gmsh (finns i `femtools/mesh.py`, funktionerna `setup` och `refine_and_mesh`):

| Inställning | Värde | Syfte |
| :--- | :--- | :--- |
| 3D-algoritm | HXT (Mesh.Algorithm3D = 10) | Parallell, snabb för stora nät. |
| 2D-algoritm | Frontal-Delaunay (Mesh.Algorithm = 6) | Jämn ytkvalitet. |
| Trådar | General.NumThreads = 0 | Alla kärnor. |
| Storlek från krökning | 24 element per 2π | Hål och radier löses upp automatiskt. |
| Lokal förfining | Distance + Threshold på kritiska ytor | Fint där spänningen utvärderas, grovt annars. |
| Geometrireparation | OCCFixDegenerated, OCCFixSmallEdges, OCCFixSmallFaces (`setup(occ_fix=True)`) | Färre meshfel från STEP. Stängs av med `occ_fix=False` om gmsh-volymen efter import avviker från CAD-volymen, t.ex. för svepta kroppar. |
| Elementtyp | P1-nät från gmsh, P2-basis i scikit-fem | Kvadratiskt fält. Raka kanter, därför lokal förfining vid krökta kritiska ytor. |

Riktvärden för elementstorlek:

- Minst 8 kvadratiska element per 90° båge i en radie där spänningen utvärderas.
- Minst 2 kvadratiska element genom tjockleken i böjbelastade tunnväggiga delar, helst 3. Är tjockleken under ungefär 1/20 av spännvidden: överväg skalmodell eller balkmodell.
- Lokal storlek h_loc vid kritisk yta, övergång till global storlek h_glob mellan 2·h_loc och 10·h_loc från ytan.
- Konvergensstudien skalar h_glob och h_loc med samma faktor, minst 1,5 mellan nät.
- Begränsar minnet finaste nätet: behåll h_glob och skala h_loc med 1,5 nedåt från det finaste nät som ryms. Ett nät med kvot under 1,2 ger brusig Richardson-extrapolering. Redovisa alla nivåer i tabell och ange avvikelsen från kravet.

Kvalitetskrav innan lösning:

- Elementkvalitet gamma (gmsh) minst 0,1 i hela nätet och minst 0,3 i utvärderingsområdet. Sämre element redovisas med position.
- Inga lösa noder eller dubbla volymer. Kontrollera att nätets volym stämmer med CAD-volymen inom 0,5 %.

STEP från CAD:

- Kontrollera enheten med nätets bounding box mot ritningen innan nätning. Fusion 360 skriver alltid STEP i cm, även när dokumentet är i mm. Konvertera med OCCT (`STEPCAFControl_Writer`, `write.step.unit MM`) eller sätt `Geometry.OCCTargetUnit = "MM"` vid import.
- gmsh läser inte kroppsnamnen i STEP. Identifiera solider via ordning och volym och redovisa volymen mot CAD.
- Jämför gmsh-volymen direkt efter import med CAD-volymen (cadquery eller CAD-programmet) inom 0,05 %, före `occ.fragment` och nätning. Avviker den: importera om med `setup(occ_fix=False)`.
- Ger gmsh "Impossible to mesh periodic surface" (sömmar på cylindrar som korsas av radier): dela soliden i CAD i kvartar eller halvor genom symmetriplanen, exportera och slå ihop med `occ.fragment`, som ger ett konformt nät över snittytorna.

Förenkling av geometri (defeaturing):

- Ta bort små radier, fasningar, hål, gängor och text som ligger utanför lastvägen och utvärderingsområdet. Dokumentera varje borttagning i rapporten.
- Behåll alla detaljer i lastvägen och i utvärderingsområdet. Inre skarpa hörn i utvärderingsområdet modelleras med verklig radie från ritningen.

Effektivitet:

- Använd symmetri när det är tillåtet.
- Spara nät per nivå (`results/<case>/mesh_<nivå>.msh`) så att de kan återanvändas mellan lastfall.
- Kör flera lastfall på samma nät med samma faktorisering av styvhetsmatrisen.

## Lösare och prestanda

- Direktlösare: pypardiso (Intel MKL, flertrådad). scipy spsolve (SuperLU, en tråd) endast under cirka 100 000 DOF.
- Mycket stora modeller: konjugerade gradienter med algebraisk multigrid (pyamg) som förkonditionerare.
- Logga DOF, meshtid, lösningstid, minnestopp och antal trådar för varje körning.
- Mät minnet för de två grövsta näten och extrapolera innan det finaste körs. Stoppa och fråga om uppskattningen överstiger 70 % av tillgängligt RAM.
- Långa körningar (över cirka 10 minuter) körs i bakgrunden med resultat sparat till fil efter varje nät, så att en avbruten studie kan återupptas.
- Styvhetsmatrisen integreras med intorder 2 (exakt för P2 på raka tetraedrar). Spänningar utvärderas med intorder 4. Egenfrekvenser löses med shift-invert där pypardiso faktoriserar.
- Uppmätt 2026-11-26 i Claude Code-molnet (4 kärnor, 15 GB), P2-statik på slank balkgeometri:

| DOF | Assemblering [s] | Lösning [s] | Minnestopp [GB] |
| :--- | :--- | :--- | :--- |
| 49 000 | 3,0 | 0,9 | 0,85 |
| 112 000 | 7,2 | 3,0 | 2,2 |
| 213 000 | 19,7 | 8,3 | 4,6 |
| 362 000 | 38,5 | 18,2 | 8,9 |

- Minnet växer ungefär 25 GB per miljon DOF. Med 70 %-regeln ger det ett tak kring 400 000 DOF i molnet. Kompakta detaljer ger mer fill-in än en slank balk och därmed lägre tak: mät alltid de två grövsta näten. Större modeller körs lokalt.
- Assembleringen tar mer tid än lösningen. Kör därför flera lastfall på samma assemblerade matris i stället för att anropa `static` en gång per lastfall.
- Den tidigare claude.ai-containern (2 kärnor, 7 GB) klarade cirka 300 000 DOF.
- CalculiX (skal, icke-linjärt): apt-versionen använder SPOOLES. Bygg `ccx_pardiso` med `tools/build_ccx_pardiso.sh` (MKL Pardiso, 2,3 gånger snabbare på samma modell). `femtools.shell.ccx_exe()` väljer den när den finns.
- Kompakt svetsad detalj (rör, flänsar, konsoler, 5 superponerade lastfall med spänningar sparade): 206 000 DOF 7,9 GB, 265 000 DOF 8,0 GB, 382 000 DOF 11,4 GB, 90–210 s per nät.
- pyamg (smoothed aggregation med stelkroppsmoder, CG, tol 1e-10) löste 265 000 DOF på 374 s per lastfall mot 20 s med pypardiso: 15–30 gånger långsammare. Bara för ett fåtal lastfall när pypardiso inte ryms i minnet; verifiera mot pypardiso på ett grövre nät.

## Verifiering

Obligatoriskt för varje beräkningsfall:

- Jämvikt: summan av reaktionskrafter plus pålagda laster ska vara under 0,1 % av pålagd last, per komponent.
- Förskjutningsstyrda och olinjära körningar: skriv ut reaktionen i alla upplag i varje körning (CalculiX `*NODE PRINT,NSET=...,TOTALS=ONLY` per upplag), så att jämvikten kan kontrolleras utan omkörning.
- Nätkonvergens: minst 3 nät. Godkänt när utvärderingsstorheten ändras mindre än 3 % mellan de två finaste. Redovisa tabell och Richardson-extrapolerat värde.
- Handräkning eller analytisk lösning för storleksordning, i ett eget skript. FEM och handräkning ska stämma inom cirka 10 % i en jämförbar punkt, annars förklaras skillnaden.
- Rimlighet: deformationsform (skalad plott), tecken och var maxvärden hamnar.
- HXT-tetraedernät kan variera cirka ±4 % i en linjäriserad spänning vid samma h. Är ändringen mellan de två finaste näten av samma storlek: redovisa serien och bedöm beslutet mot spridningen. Avgör den beslutet: frys nätet och förfina lokalt.
- Öppna profiler (vinkel, U) med tvärlast: kontrollera lastens läge mot skjuvcentrum. Ren böjteori räcker inte som handräkning när lasten angriper utanför skjuvcentrum. Den linjäriserade nominella spänningen fångar inte plåtböjningen genom tjockleken i benen: lägg ett snitt tvärs profilen nära roten och redovisa ytspänningen (hot-spot).
- Singularitet: en topp som växer för varje förfining är en singularitet och rapporteras inte som spänning. Utvärdera med verklig radie, linjariserad spänning eller hot-spot-metod och ange vilken.

## CFD

- Laminärt med `femtools.flow`, turbulent med `femtools.openfoam` (se `CLAUDE.md` för nätning från STEP och efterbehandling).
- Nätstudie krävs för varje storhet som används i ett beslut (Δp, flödesfördelning, värmeövergång): minst två nät med cellstorlek i kvot minst 1,5, helst tre. Redovisa storheten per nät och ange skillnaden mellan de två finaste som osäkerhet. Utan nätstudie redovisas resultatet som osäkert med en uppskattad marginal och motivering.
- Spara CFD-nätet (`fluid.msh` och `constant/polyMesh`) per nivå och återanvänd det. gmsh HXT ger inte samma nät mellan körningar: samma h gav Δp +6–7 % i en upprepad körning.
- Med SIMPLE på tetraedrar som stannar vid residualer 1e-3–1e-2 redovisas storheten som medel och min–max över andra halvan av iterationerna. RANS-modellens fel (k-ω SST cirka ±3–5 % i friktion) läggs till nätosäkerheten.
- Fri vattenyta (skrov, flytande detaljer): interFoam med VOF och lokal tidsstegning (LTS, `localEuler`) i OpenFOAM v2406 från openfoam.com. Använd inte apt-paketets v1912: dess interFoam divergerade i steg 2–3 på snappyHexMesh-nät, även enfas, där pimpleFoam gick på samma nät. Bakgrundsnätet läggs så att en cellyta ligger exakt i stillvattenlinjen; annars får inloppet och startfältet fel vattennivå (en halv cell). Kontrollera nivån långt från skrovet efter körningen (median av ytans höjd ≈ 0).
- Ytan till snappyHexMesh tas från en sammanfogad (fuse i gmsh OCC) våt yta, inte från STEP-delarna var för sig: överlappande delar ger spalter och dåliga celler.
- Med fast skrov och LTS svänger motståndet runt ett medelvärde (nivån gungar i domänen). Redovisa medel och min–max över andra halvan av iterationerna och minst två perioder. Kraften per patch (skrov, fenor) innehåller hydrostatik som bara tar ut sig över hela den våta ytan: använd totalkraften för motstånd och lyft, patcharna bara för våt area.

## Visning och betraktarvy

- Alla vyer visar produkten som en människa ser den när hon står framför produkten i monterat läge: framifrån med uppåt uppåt. En väggmonterad produkt ses från rummet, inte från väggen. En bänk- eller golvstående produkt ses från användarens sida.
- Framsidan anges i projektbladet som `betraktarvy.fram` (riktning från produkten mot betraktaren) och `betraktarvy.upp`. Är den inte självklar ur ritning eller montage frågar agenten. `projektblad.check` stoppar om den saknas (standardversion 5.0 och senare).
- Regeln gäller 3D-visaren (startvy "Fram iso"), lastskissen, resultatbilder och snitt i PDF-rapporten, CAD-vyer (skärmbilder och renderingar från Fusion 360 eller SolidWorks) och skisser. Snitt och detaljvyer från andra håll får läggas till och märks med betraktningsriktning ("sedd från väggen", "underifrån").
- CAD-ritning, även utan beräkning (Fusion 360 via API, SolidWorks, skisser): bestäm framsidan före modellering och fråga om den inte är självklar. Sätt hemvyn (Home/ViewCube i Fusion, vyn Front i SolidWorks) så att produktens framsida är Front och hemvyn är "Fram iso", och ta skärmbilder därifrån. Arbetsgången står i skillen cad-ritning.
- Interaktiv 3D-visare är standardleverans i varje beräkning, bredvid PDF-rapporten: `femtools.webreport` med nät, alla lastfall (von Mises, huvudspänning, förskjutning med skalfaktor), termik när den ingår och CFD-fält (`Report.flow` med `openfoam.read_case`: |U| i snitt, väggtryck, strömlinjer) när CFD ingår. Samma tabeller som rapporten. Publiceras som artifact, utan datornamn eller Drive-sökvägar. Har modellen singulära toppar (svetsrot, skarpa hörn) läggs först ett von Mises-fält kapat vid Rp0,2 (`np.minimum(vm, Rp)`, med taket i fältnamnet) och därefter råfältet med `limit`, så att startvyn visar fördelningen och inte en topp som inte utvärderas.
- Spara nodala fält till fil i varje körning (t.ex. pickle med p, t, nodvärden per lastfall och temperatur) så att visaren kan byggas utan omkörning.
- Vyer och lastskisser av stora STEP-sammanställningar (hundratals kroppar) ritas från en OCP-triangulering (`BRepMesh_IncrementalMesh`, cadquery-ocp), sparad till fil och återanvänd, inte från gmsh-ytnät.

## Acceptanskriterier

- Säkerhetsfaktorer enligt projektbladet. Saknas de beräknas inget slutresultat, agenten frågar.
- Max deformation: L/300 om projektbladet inte anger annat.
- Spänningsutvärdering: von Mises för segt stål och aluminium. Lokala singulariteter vid vassa inre hörn ignoreras om de inte är utmattningskritiska. Är de utmattningskritiska utvärderas de med hot-spot- eller kerbspänningsmetod.
- Flagga alltid: von Mises över sträckgränsen (linjär analys ogiltig lokalt), knäckning som kan vara dimensionerande, stora deformationer (över cirka 1/10 av tjockleken).
- Krock och intryckning: kvasistatiskt med `femtools.impact` (förskjutningsstyrd stel motpart, NLGEOM, plasticitet). Kurvan F–δ ger energin W = ∫F dδ; krockenergin i projektbladet läses av på kurvan. Kriteriet (till exempel största huvudtöjning mot brottöjning med faktor) står i projektbladet. Redovisa var töjningen sitter (dragen eller tryckt sida, insida eller yta). Flytkurvan får inte falla (lösaren stannar); kontaktstyvheten väljs cirka E/5 för punktkontakt och E/10 för linjekontakt mot plan, och påverkan kontrolleras med en körning med halverad styvhet. Kvasistatisk analys bortser från töjningshastighet och tröghet; använd materialdata vid krockens töjningshastighet när de finns.

## Utmattning, egenfrekvens och knäckning

- Utmattning, grundmaterial: Kf = 1 + q(Kt − 1). Goodman eller Gerber med korrigerad utmattningsgräns (yta, storlek, tillförlitlighet). Säkerhetsfaktor mot utmattning redovisas separat från statisk.
- Utmattning, svetsar: nominell spänning eller hot-spot-spänningsvidd mot FAT-klass enligt EN 1993-1-9, EN 1999-1-3 eller IIW. Variabel amplitud med Palmgren-Miner. Ange FAT-klass och källa.
- Egenfrekvens: modalanalys med verkliga randvillkor och tillsatta massor. Marginal mot drivfrekvenser och deras övertoner anges i projektbladet. Riktvärde om inget anges: minst 20 % (gäller även skillen fem-berakning). Går marginalen inte att nå (täta moder, till exempel en ram med hög massa och öppen sida), beräknas det påtvingade svaret vid drivfrekvensen: modal superposition, dämpning ζ 2 % (svetsad eller bultad stålram) om inget annat är känt, excitation från obalans F = m·e·ω² med e = G/ω (balanseringsgrad enligt ISO 21940-11; rotormassa och G-grad märks ANTAGET om de saknas). Vibrationshastigheten jämförs med zongränserna för maskinens storlek: ISO 10816-1 bilaga B klass I upp till 15 kW (A/B 0,71, B/C 1,8, C/D 4,5 mm/s rms) och ISO 20816-3 över 15 kW. Obalanskraften verkar i planet vinkelrätt mot rotoraxeln (stående motor: horisontellt). Redovisa också vilka åtgärder som flyttar moderna, och verifiera med mätning vid driftsättning.
- Knäckning: linjär buckling-analys ger lastfaktor. Tunnväggiga eller imperfektionskänsliga konstruktioner kräver icke-linjär analys eller standardens reduktionskurvor.
- Tunna skal (R/t över cirka 100): icke-linjär kollaps med `femtools.shell` (NLGEOM, plasticitet, förskjutningsstyrd last), kollapslast = högsta kraft före första fallande gren. Imperfektion som Koiter-form med halvvåglängden l = π√(Rt)/(12(1−ν²))^¼ och amplitud ξ·t i ett svep (minst ξ 0; 0,1; 0,25; 0,5), med en svag omkretsstörning så att symmetrin bryts. Redovisa jämförelse mot NASA SP-8007 (knockdown γ). Linjär `*BUCKLE` i CalculiX används inte för S8R (falska moder). Nät: strukturerat (meridian × omkrets, `revolve_shell(structured=True)`) med S8R och nätstudie på hela modellen; inte ostrukturerat nät med lokala förfiningszoner. Kollapslasten godtas bara när kraftkurvan har en fallande gren efter toppen (`peak_last` falskt) och vågmönstret inte följer nätet. Byter kollapsformen plats mellan näten (till exempel hals → vägg) används inte Richardson: redovisa ändringen mellan de två finaste och formen per nät. Gränslast där lösaren stannar vid toppen (snäppknäckning) godtas när sista inkrementet är under 0,1 % av förskjutningen och dF/dδ ≈ 0. Projektbladet anger imperfektionsformen; för rotationsskal Koiter axisymmetrisk, inte affin mot linjär knäckform.

## Rapport och spårbarhet

Detaljerade krav och mall finns i skillen fem-rapport. Kärnreglerna:

- Fallmapp: `<projektmapp på Drive>/FEM/<YYMMDD_case>/` med `inputs.json` (projektblad), `src/` (skript, handräkning), `results/` (nät, resultatfiler), `fig/` och `report.md`. Arbetskopia i molnet läggs utanför repot (t.ex. `~/fem-cases/<YYMMDD_case>/`); `cases/` och `results/` är spärrade i `.gitignore`.
- Rapport som PDF (stående A4), filnamn `YYMMDD <namn>.pdf`, när rapporten ska delas. Skisser och diagram som SVG, fältplottar som PNG.
- Lastskiss först (fig. 1): ritad från analyserad geometri med alla laster (storlek, riktning, angreppsyta, lastfall), alla upplag med låsta DOF, symmetriplan, koordinatsystem, mått och reaktionskrafter. Antaganden märks [ANTAGET]. BC-tabell under skissen.
- Figurerna nedan och i skillen fem-rapport (fig. 1–7) är ett minimum, inte ett tak. Agenten lägger själv till de figurer som behövs för att förstå resultatet eller fatta beslutet, till exempel utnyttjandegrad, huvudspänningsriktningar (lastväg), kontakttryck, modformer, känslighetsstudie eller jämförelse före och efter en ändring. Varje extra figur har samma bildtext som övriga plus en mening om varför den behövs.
- Figurerna byggs med byggstenarna i `femtools.report` (L2-projektion, snittuttag, enhetlig stil). Ny figurtyp som blir återkommande läggs in där med test.
- Alla bilder ritas i betraktarvyn (se Visning och betraktarvy). Resultatbilder: deformation (hel modell, förstoringsfaktor angiven), von Mises (skala 0 till Rp0,2, max markerat), detaljvy med nät kring kritisk punkt, minst två snitt (snittplan markerade i översiktsbilden, samma färgskala), konvergensplott. Modform eller bucklingform när relevant.
- Varje resultatbild har bildtext med siffror: vad som visas, var och hur stort (utnyttjandegrad mot gräns), varför, tillförlitlighet (konvergerat, singularitet) och konsekvens.
- Skilj VERIFIERAT från ANTAGET.
- Ange version av denna standard, femtools-version och commit-hash (`femtools.__version__`, `git rev-parse --short HEAD`) och projektbladets innehåll i rapportens början.

## Verktygsregister

Flyttat till `docs/verifiering.md` (v4.0) så att registret ligger bredvid koden och testerna i `femtools/verify.py`. Regeln gäller oförändrat: ett verktyg används i beräkningar först när det är verifierat mot handräkning och infört i registret.

## Erfarenhetsbank

Lärdomar från genomförda beräkningar. Varje post: datum, projekt, lärdom, åtgärd i standarden.

| Datum | Projekt | Lärdom | Åtgärd |
| :--- | :--- | :--- | :--- |
| 2026-11-17 | Tryckkraft skärverktyg | Spänningstopp i skarp slitsrot konvergerar inte. | Krav på verklig radie i utvärderingsområdet. |
| 2026-11-17 | Allmänt | scipy spsolve är enkeltrådad och blir flaskhals för 3D P2. | pypardiso som standardlösare. |
| 2026-11-17 | Allmänt | gmsh i claude.ai-containern kräver systembiblioteket libglu1-mesa (apt-get install libglu1-mesa libxcursor1 libxinerama1 libxft2). | Står i beräkningsmiljön för webben. |
| 2026-11-19 | Allmänt | Rapporter utan lastskiss och snittbilder är svåra att granska och återanvända. | v3.0: obligatorisk lastskiss, resultatbilder och bildtexter. Detaljer i skillen fem-rapport. |
| 2026-11-19 | Allmänt | apt-get install libglu1-mesa misslyckas ("Unable to locate package") i en ny container tills apt-get update körts. | Kör apt-get update före apt-get install i beräkningsmiljön. |
| 2026-11-19 | Allmänt | Nodvärden som medelvärde av elementvärden gav 26,9 MPa i snittet mot 30,0 MPa (balkteori), cirka 10 % för lågt vid ytan. | femtools.report använder L2-projektion till P1. Jämför alltid snittvärden mot handräkning. |
| 2026-11-19 | Allmänt | SolidWorks-materialfiler (.sldmat) från tjänsteleverantörer avvek från tillverkarens datablad: PA 2200 E 2 000 mot 1 650 MPa, PA 3200 GF E 3 600 mot 3 200 MPa, Alumide α 1,2e-5 (fysikaliskt omöjligt, under aluminiums värde). | Materialdata hämtas från tillverkarens datablad och kontrolleras mot minst en annan tillverkare. .sldmat-filerna rättade. |
| 2026-11-26 | Allmänt | gmsh kräver libGLU även i Claude Code-molnet (`OSError: libGLU.so.1`). | Uppstarten i `CLAUDE.md` kör `apt-get update` och `apt-get install` före `pip install`. |
| 2026-11-26 | Allmänt | Registret angav femtools.report 1.1.0 som verifierat, men koden fanns inte i repot (bara 1.0.0). | Registret ligger nu i repot och verify.py måste täcka varje registrerat verktyg. |
| 2026-11-26 | Allmänt | intorder 4 för P2-styvheten gjorde assembleringen 3,4 gånger långsammare än intorder 2 utan noggrannhetsvinst (10,3 mot 3,0 s vid 49 000 DOF). Modal med scipy shift-invert (en tråd) tog 26,7 s mot 6,5 s med pypardiso. | femtools 1.2.0: intorder 2 för K, pypardiso i modal. verify 14 s → 8 s, samma resultat. |
| 2026-11-26 | Allmänt | gmsh HXT med flera trådar ger inte identiskt nät mellan körningar (plåt med hål: 33 651–33 852 DOF, σ_max 32,9–33,4 MPa). | Spara nätet (`.msh`) per nivå och återanvänd det. Krävs exakt reproducerbarhet: `setup(threads=1)`. |
| 2026-11-26 | Allmänt | P2-solidmodell av svetsad rörram: 0,26 M DOF 3,5 GB, 0,50 M DOF 6,7 GB, 0,93 M DOF 11,8 GB (över 70 %-gränsen), 1,4 M DOF överskred 15 GB och containern startades om (alla bakgrundsjobb förlorades). Kompakt axel: 0,14 M DOF 2,5 GB, 0,25 M DOF 4,0 GB. | Minnet växer ungefär 13 GB per miljon DOF för solidmodeller, vilket ger ett tak kring 0,8 M DOF i molnet. Mät de två grövsta näten, extrapolera, och kör aldrig två stora jobb samtidigt. |
| 2026-11-26 | Allmänt | `basis.get_dofs()` utan argument ger bara randens frihetsgrader. Summering av pålagd last med volymkraft blev 10 % fel i jämviktskontrollen. | Summera per komponent över `nodal_dofs[i]` och `edge_dofs[i]` (P2). |
| 2026-11-26 | Allmänt | Rör ritade som solida stänger i CAD (förenklad modell) gav fel massa och styvhet. | Jämför STEP-volym per balk med katalogens kg/m före meshning. Ersätt med verkligt tvärsnitt. |
| 2026-11-26 | Allmänt | Spänningen 4–12 mm från ett inre hörn vid svetsrot växte med förfiningen (111 → 137 MPa) fast den låg utanför hörnet. | Utvärdera svetsdetaljer med linjäriserad spänning per snitt (minsta kvadrat-anpassning a + b·y + c·z) och IIW hot-spot 0,4t/1,0t, inte max i en zon. |
| 2026-11-26 | Allmänt | En fast rapportfunktion med ett givet antal figurer styr agenten mot just de figurerna. | femtools.report byggd som byggstenar; standardfigurerna är minimum och agenten väljer extra figurer med motivering. |
| 2026-11-26 | Allmänt | Fusion 360 exporterar STEP i cm oavsett dokumentets enhet. | Enhetskontroll av STEP före nätning (Meshning, STEP från CAD). |
| 2026-11-26 | Allmänt | gmsh 4.x kunde inte näta en Fusion-solid ("Impossible to mesh periodic surface"); ombyggnad i gmsh OCC med samma radier misslyckades på fillets. Kvartsdelning i CAD + `occ.fragment` fungerade. | Rutin i Meshning, STEP från CAD. |
| 2026-11-26 | Allmänt | Konvergens av max von Mises i ett hörn med R4 sjönk med finare nät (107 → 81 → 70 MPa): grova nät med låg elementkvalitet (γ 0,01–0,03) överskattar. | Avtagande serie: finaste värdet är konservativt. Kontrollera γ i utvärderingsområdet. |
| 2026-11-26 | Allmänt | Toppvärde i integrationspunkt och L2-projicerat nodvärde skiljer upp till 25 % i hörn. | Utvärdera max av båda och redovisa vilket som styr. |
| 2026-11-26 | Allmänt | OpenFOAM v1912 från apt: functionObject `surfaceFieldValue` kraschar ("IOstream sha1"), `#includeFunc` med argument tolkas inte, scotch saknas (decomposePar method hierarchical fungerar). | Efterbehandla Δp och flöde i Python ur polyMesh och tidskataloger; inga function objects i controlDict. |
| 2026-11-26 | Allmänt | STEP → OpenFOAM: gmsh-tetraeder med fysiska grupper inlet/outlet/walls, msh 2.2, `gmshToFoam`, `transformPoints -scale 0.001`; väggpatchen blir typ `patch` och måste ändras till `wall` för väggfunktioner. Inloppshastigheten ska räknas mot nätets facetterade area (1,6 % mindre än cirkeln). | Står i CFD-reglerna i `CLAUDE.md`. |
| 2026-11-26 | Allmänt | Facetterade ytor ger fel resultantkraft om traktion räknas mot teoretisk area (stutsände 179 mot 199 mm², last 180 i stället för 200 N). | Räkna traktion som F / nätets area och kontrollera ΣR per delfall. |
| 2026-11-27 | Allmänt | Nodala fält sparades inte i fallet; den interaktiva visaren krävde omkörning av FEM och CFD. CFD med samma h gav Δp +6–7 % (icke-identiskt nät). Visaren öppnade från väggsidan, inte framifrån. | Fält sparas i varje körning, CFD-nätstudie och sparat nät, betraktarvy i projektbladet (v5.0). |
| 2026-11-27 | Tunnväggigt rotationsskal (dryckesburk) | CalculiX `*BUCKLE` med S8R gav brusformade moder under den klassiska knäcklasten, även med konsistenta randlaster, strukturerat nät och S8. Icke-linjär kollaps på perfekt cylinder gav 2 616 N mot klassiska 2 652 N och Koiter ξ 0,1 +3,3 %. | Kollapslast med icke-linjär analys; `*BUCKLE` för S8R används inte (Knäckning). |
| 2026-11-28 | Tunnväggigt rotationsskal | S8R på ostrukturerat nät med lokal förfining i en hals gav falsk kollaps: lasten sjönk med förfiningen (942 → 684 N), vågantalet följde nätet (37 → 70) och kurvan saknade fallande gren. S8 på samma nät gav "nonpositive jacobian" eller låsning (cylinder +14 % vid h = l/3). Strukturerat nät med S8R gav riktig kollaps som konvergerar (1 599 / 1 389 / 1 300 N vid h 2,25 / 1,5 / 1,0). | Knäckning: strukturerat nät, S8R, krav på fallande gren. `write_inp(quad_type=)`, `orient()` kontrollerar normalernas riktning. |
| 2026-11-27 | Tunnväggigt rotationsskal | Lokal nätförfining som omfattade en hårnålsvikt (två skalytor med motriktade normaler, falsen) stoppade CalculiX direkt: "gen3dnor: size of estimated shell normal ... smaller than 1.e-10". | Förfiningszoner slutar före hårnålar och tätt vikta detaljer; där behåller nätet grundstorleken. |
| 2026-11-27 | Tunnväggigt rotationsskal | CalculiX frd innehöll bara expanderade 3D-noder för skal. | `*NODE FILE, OUTPUT=2D` ger mittytans noder; `femtools.shell.collapse_step` gör det. |
| 2026-11-27 | Allmänt | CalculiX från apt (SPOOLES) tog 2,3 gånger längre tid än samma version byggd med MKL Pardiso. | `tools/build_ccx_pardiso.sh` och `ccx_exe()` (Lösare och prestanda). |
| 2026-11-27 | Allmänt | `material()` hanterade inte typvärden för metaller med tjockleksintervall. | femtools 1.5.0: tjockleksuppslag även för TYPVARDE-metaller. |
| 2026-11-28 | Transient termik (vätska i keramikkärl) | pypardiso: ny `PyPardisoSolver()` vid varje omfaktorisering i en tidsloop läckte MKL-minne tills processen dödades (rc 137) vid 245 000 DOF. | `heat_transient_coupled` återanvänder lösaren och anropar `free_memory(everything=True)` före omfaktorisering. Samma mönster i nya tidsloopar. |
| 2026-11-28 | Transient termik (tunn keramikvägg) | Kallstart av en 3 mm vägg har tidsskalan t²/a ≈ 12 s. Implicit Euler med dt 0,5 s de första 120 s och 5 s därefter gav samma resultat som dubbla tidssteg inom 0,05 K. | Dela upp tidsaxeln i segment (fint i början) och redovisa en tidsstegsstudie bredvid nätstudien. |
| 2026-11-28 | Transient termik (öppen vätskeyta) | Avdunstning stod för cirka 60 % av värmeförlusten från en kopp med 85 °C vatten, och korrelationen för plan fri yta gäller inte säkert för en yta som ligger nedsänkt i kärlet (känslighet ×0,5 gav +6,7 K efter 30 min). | Avdunstning beräknas med värme–massanalogi (Chilton–Colburn) och redovisas alltid med känslighetsstudie eller mätning (vägning) som kalibrering. |
| 2026-11-28 | Allmänt | Projektbladets krav (SF_y, lastfall med riktning, låsta DOF) är skrivna för hållfasthet; ett termiskt fall måste fylla dem med "ej tillämpligt" och termiska indata (starttemperatur, omgivning, luftfuktighet, underlag) saknar egna fält. | Förslag till nästa huvudversion: `analystyp` i projektbladet med egna krav för termik. |
| 2026-11-28 | Allmänt | WSL utan sudo: gmsh kräver libGLU. `apt-get download` + `dpkg -x` till en egen katalog och `LD_LIBRARY_PATH` fungerar; venv kan skapas med `--without-pip` och pip startas från ett wheel. | Står i `CLAUDE.md` under Uppstart. |
| 2026-11-28 | Transient termik (kopp med svept öra) | gmsh OCC-reparationen (OCCFixSmallFaces/-Edges) ändrade en Fusion-solid med ett svept öra och fillets: volymen sjönk från 73,83 till 73,16 cm³, och `occ.fragment` med en låda gav överlappande delar och ingen keramik. Utan reparationen var volymen exakt och nätet felfritt (γ_min 0,14–0,24, volym inom 0,4 %). | femtools 1.6.1 `setup(occ_fix=False)`; volymkontroll mot CAD direkt efter import (Meshning, STEP från CAD). |
| 2026-11-28 | Kärl med givet volymkrav | Ett kärl som ska rymma en given volym ritades parametriskt i Fusion 360 (revolve, shell, fillets, sweep), och kantdiametern justerades med sekantmetod mot kavitetens volym, beräknad med `TemporaryBRepManager` (kon genom väggens mitt minus kärlet). 3,00 dl nåddes på fyra iterationer, och cadquery gav samma volym (300,02 cm³) på exporterad STEP. | Volymkrav löses i CAD med parametrar och kontrolleras oberoende på STEP före nätning. |
| 2026-11-28 | Transient termik (konisk kopp) | Randklassning med fasta radier (r < 37 mm) fungerar inte för koniska väggar. Klassning mot väggens mittyta r_mid(z), beräknad ur projektbladets geometriparametrar, gav entydiga ränder (varje facett i exakt en grupp). | Randklassning av rotationskroppar görs mot geometrifunktioner ur projektbladets parametrar, inte mot fasta tal. |
| 2026-11-30 | Svetsad rörram ur STEP | OCP 8 (cadquery-ocp) saknar `TDF_LabelSequence` och `Bnd_Box.Get`; matchning av kroppar på bounding box missade lutande rör. | Inventering med gmsh, sedan OCP med `CornerMin/CornerMax`; matcha kroppar på tyngdpunkt och volym. |
| 2026-11-30 | Svetsad rörram ur STEP | Balkmodell ur rörkropparnas axlar (PCA, förlängda axlar snappade med närmaste punkt) gav falska förband i förlängningszonerna och saknade lastnoder. | Kräv minst en punkt inne i ritat segment per förband, lägg fasta snittpunkter för laster och upplag, kontrollera modellens massa mot känd vikt. |
| 2026-11-30 | Vinkelprofil som konsol | Last 21 mm från skjuvcentrum: FEM gav cirka 60 % högre nominell spänning än ren böjteori (vridning med förhindrad välvning). | Se Verifiering; sluten profil med lasten i profilens plan. |
| 2026-11-30 | P2-tet med HXT | Tre nät gav icke-monoton serie (3,7 % mellan de två finaste); omkörning med samma h ändrade värdet 4 %. | Se Verifiering. |
| 2026-12-03 | Allmänt | `static(..., D=ndarray)` gav reaktionen R ≈ 0 eftersom ndarray har metoden `.all()` (bool) och togs för en DofsView. Jämviktskontrollen kunde inte göras med egna DOF-listor. | femtools 1.6.2: typkontroll och summering över alla nod- och kant-DOF; `plate_hole()` kontrollerar jämvikten. |
| 2026-12-03 | Snäppklack i FDM-plast (U-klipp) | Uy låst på hela symmetriplanet x = 0 gav en topp i sätets botten som växte med nätet (90 → 111 MPa); med bara Ux på planet och Uy i en nod konvergerade den till 58 MPa inom 0,5 % och stämde med Winkler inom 1,4 %. | Randvillkor: symmetriplan låser bara normalkomponenten. |
| 2026-12-03 | Snäppklack i FDM-plast (U-klipp) | Förskjutningsstyrd snäpp ger samma töjning i PLA och PETG (3,3 %); bara krafterna skalar med E. Förskjutning föreskrevs genom att skala en enhetslast på kontaktytan (linjärt, exakt). En fas 0,8 mm på sätet lämnade 0,7 mm i bakbalken vid ytorna och begränsade urtag, eftersom väggen utanför fasen styr. | Utvärdera töjning för snäppfall och redovisa krafter per material. Förslag: föreskriven förskjutning i `static_ext`. |
| 2026-12-10 | Momentstöd med tapp i hål | Traktion = F / projicerad area (2·r·L) på en halvcylinder gav pålagd kraft π/2 ≈ 1,57 gånger avsedd. Jämviktskontrollen stämde (reaktionen följer den pålagda), så felet syntes först när den pålagda kraften jämfördes med den avsedda. Ett tidigare fall hade samma fel. | Randvillkor: verklig area och assert på ΣF mot avsedd kraft. Rättelse redovisas i nästa rapport för samma objekt. |
| 2026-12-10 | Svetsad konsol ur STEP | Låsning vald med facettmittpunkt i ett plan tog med ytor på en annan del i samma plan; spänningen i den bärande profilen blev nästan noll. | Randvillkor: ränder väljs med normal, läge och utsträckning; area mot CAD. |
| 2026-12-10 | Vinkelprofil som momentstöd | Linjäriserad nominell spänning 44 MPa/kN vid roten, men ett snitt tvärs profilen visade plåtböjning genom tjockleken i det liggande benet med ytspänning cirka tre gånger den nominella. | Verifiering: snitt och hot-spot för öppna profiler. |
| 2026-12-10 | Bultat momentstöd | Fyra M10 i en tät grupp nära en lagerbalk, lasten cirka 100 mm från gruppens centrum: krävd klämkraft 11–17 kN per skruv vid µ 0,2. A2-70 med torr gänga (F_M,min cirka 12 kN) räcker inte; 8.8 eller A4-80 med glidpasta gör det. | Randvillkor: glidkontroll enligt VDI 2230 för växlande tvärlast. |
| 2026-12-10 | Ram med liten drivmotor | Vibrationen jämfördes med ISO 20816-3, som gäller maskiner över 15 kW; drivmotorn var under 1 kW, och ISO 10816-1 klass I gäller. En mod 0,3 % från motorvarvtalet gav svaret vid resonanstoppen (zon B), bultad ram zon A. | Utmattning, egenfrekvens: zongräns efter maskinstorlek. |
| 2026-12-10 | STEP med 576 kroppar | gmsh 2D-ytnät av hela sammanställningen tog över 10 min och avbröts; OCP `BRepMesh_IncrementalMesh` tog 3 min. OCP 8: `TopoDS.Face(...)`, inte `TopoDS.Face_s`. | Visning: OCP-triangulering för vyer av stora sammanställningar. |
| 2026-12-10 | 3D-visare med svetsad konsol | Färgskalan gick till den singulära toppen vid svetsroten (cirka 4 gånger Rp0,2); hela detaljen blev en färg och toppens utnyttjande visades som om det vore utvärderat. | Första fältet kapas vid Rp0,2 och namnges så, råfältet läggs efter (v6.0). |
| 2026-12-10 | Krock av plastskrov (CalculiX) | Stel halvsfär som `*RIGID BODY` med bara REF NODE: rotation kring sfärens centrum blev en nollmod och lösaren stannade; referensnodens nummer krockade dessutom med sfärens noder. | `femtools.impact`: egen låst ROT NODE och referensnoder numrerade över motpartens noder. |
| 2026-12-10 | Krock av plastskrov (CalculiX) | Sidokrock mot rör: rörets insida togs med som slavyta och kontakten konvergerade inte; en flytkurva som föll (65 → 62 MPa) stoppade lösaren; penalty E/5 var för styv för linjekontakt. | `impact`: `nmin` filtrerar slavytor mot motparten, flytkurvan får inte falla, penalty cirka E/10 för linjekontakt (Acceptanskriterier). |
| 2026-12-10 | Allmänt | I CalculiX gäller FREQUENCY på `*NODE FILE`/`*EL FILE` även `*NODE PRINT`: med frekvens 10 fick kraftkurvan bara var tionde punkt. | `impact`: `freq` styr båda, freq 1 för hela kurvan. |
| 2026-12-10 | Allmänt | Två tunga jobb samtidigt i molnet (CalculiX 7,5 GB och P2-statik 9,5 GB) dödades av minnesgränsen vid cirka 14 GB totalt. | Ett tungt jobb åt gången i molnet; minnet mäts per jobb. |
| 2026-12-14 | Fri yta runt liten flytande farkost | interFoam (OpenFOAM v1912, apt) divergerade på snappy-nät som pimpleFoam klarade; v2406 från openfoam.com gick stabilt med samma nät och inställningar. Inloppets vattenyta låg 8 mm för högt när ingen cellyta låg i vattenlinjen, och nivån i hela domänen steg 6 mm. | CFD: fri yta med v2406, cellyta i vattenlinjen, nivåkontroll. |
| 2026-12-14 | Allmänt (3D-visare) | Visare med flera fall bredvid varandra (cirka 3 m stor modell i mm) fick svarta prickar på skrovet: kamerans djupintervall var fast 1e-3–1e7 och djupbufferten räckte inte (z-fighting). | `webreport`: kamerans near/far sätts till R·1e-3 och R·1e3 (R = modellens omskrivna radie) från femtools 1.7.0. Granska alltid en skärmbild av visaren före publicering. |

## Revisionsprocess

- Efter varje avslutat beräkningsfall föreslår agenten ändringar i standarden: nya lärdomar, nya verifierade verktyg, nya material. Förslaget redovisas som en lista i slutet av rapporten.
- Ändringen görs som pull request i fem-tools. Marcus granskar och godkänner genom att merga. Versionsnumret höjs och revisionsloggen fylls i i samma pull request.
- Mindre ändring (ny post i erfarenhetsbank, verktygsregister eller materialdata) höjer andra siffran, t.ex. 4.0 till 4.1. Ändring av regler eller kriterier höjer första siffran.
- Lärdomar skrivs generiskt (typ av detalj och fenomen), aldrig med kundnamn, artikelnummer eller ritningsnummer.
- Efter merge kopieras filen till Drive-mappen "Projektstandard för FEM-beräkningar". Föregående version flyttas till `_arkiv/` med version och datum i filnamnet.
