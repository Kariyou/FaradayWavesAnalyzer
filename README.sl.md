# FaradayWavesAnalyzer

[English](README.md) | **Slovenščina**

**WaveLab** je interaktivno namizno orodje za analizo fotografij Faradayevih valov na vodni gladini. Poišče rob posode, popravi njegovo eliptično obliko na sliki, zazna ekstreme intenzitete valovnega vzorca in oceni prevladujoči azimutalni način.

## Kaj so Faradayevi valovi?

Faradayevi valovi so stoječi valovi, ki nastanejo na prosti gladini kapljevine, kadar posodo tresemo v navpični smeri. Michael Faraday jih je opisal leta 1831.

<p align="center">
  <img src="faraday_sketch.sl.svg" alt="Stranski pogled na tresočo se posodo s stoječim valom na vodni gladini" width="600">
  <br>
  <em>Shematski stranski pogled (ni v merilu). Polna in črtkana črta: gladina z zamikom polovice valovne periode (1/f).</em>
</p>

Pod kritičnim pospeškom tresenja ostane gladina v bistvu ravna, razen majhnega vpliva meniskusa ob stenah. Nad njim ravna gladina postane nestabilna in zraste pravilen vzorec. Gre za *parametrično nestabilnost*: tresenje periodično spreminja efektivni težni pospešek, podobno kot otrok med zagonom gugalnice spreminja njen parameter. Valovi običajno nihajo s **polovico vzbujevalne frekvence**.

Valovno dolžino določa predvsem vzbujevalna frekvenca. Za idealno kapljevino z globino $h$, gostoto $\rho$ in površinsko napetostjo $\sigma$ valovno število $k = 2\pi/\lambda$ sledi iz disperzijske relacije

$$\omega^2 = \left(gk + \frac{\sigma}{\rho}k^3\right)\tanh(kh), \qquad \omega = \pi f$$

kjer je $f$ vzbujevalna frekvenca. Višja frekvenca pomeni krajšo valovno dolžino.

Glede na frekvenco, amplitudo, kapljevino in posodo lahko nastanejo proge, kvadrati, šestkotniki ali zapletenejše strukture. V majhni okrogli posodi stene močno vplivajo na obliko vzorca, ki je blizu praga pogosto podoben enemu samemu krožnemu načinu

$$\eta(r,\theta,t) \propto J_m(kr)\cos(m\theta)\cos(\omega t)$$

kjer je $\eta$ višina gladine, $J_m$ Besselova funkcija, $m$ pa šteje vozelne premere. To kotno simetrijo skuša prepoznati WaveLab. Ker fotografija beleži odbito ali prepuščeno svetlobo in ne višine, ima lahko vzorec intenzitete drugačno simetrijo (pogosto $2m$), zato dobljeno vrednost preverite na sliki.

## Funkcije

- Samodejno zaznavanje notranjega roba (Houghova transformacija in prileganje elipse) ali ročna izbira točk
- Preslikava elipse v krog pri poševnih pogledih
- Pasovno filtriranje z nastavljivimi merili
- Zaznavanje temnih, svetlih ali obojih ekstremov
- Razvitje v polarne koordinate in kotni Fourierov spekter
- Izvoz slike (PNG) in podatkov o vrhovih (CSV)

## Namestitev

Potrebujete Python 3 s knjižnico Tkinter (vključena je v standardni namestitveni program za Windows).

```bash
git clone https://github.com/Kariyou/FaradayWavesAnalyzer.git
cd FaradayWavesAnalyzer
pip install numpy opencv-python scipy matplotlib
```

## Zagon

```bash
python "wave_lab_v2 (1).py"
```

Vzorčne fotografije so v mapi `slikeFaraday/`.

## Uporaba

1. **Open photograph**: odprite fotografijo (JPG, PNG, TIFF ali BMP).
2. **Označite notranji rob** na enega od dveh načinov:
   - *Samodejno:* pritisnite **Select centre**, kliknite blizu sredine vodne gladine in nato pritisnite **Auto detect rim (Hough)**.
   - *Ročno:* kliknite 8–12 točk po celotnem notranjem robu (potrebnih je vsaj 5).
3. Preverite, ali se zelena elipsa ujema z robom. Če se ne, pritisnite **Reset** in ga označite ročno.
4. Prilagodite nastavitve zaznavanja in izberite **Dark** (temni), **Bright** (svetli) ali **Both** (oboji).
5. Pritisnite **Run analysis**.
6. Za shranjevanje rezultatov pritisnite **Export PNG + CSV**.

## Nastavitve zaznavanja

Dolžine so podane kot delež popravljenega polmera roba R.

| Nastavitev | Privzeto | Razpon | Pomen |
|---|---|---|---|
| Analysis radius | 0.65 | 0.2 – 0.9 | Polmer analiziranega osrednjega kroga |
| Noise smoothing | 0.015 | 0.004 – 0.05 | Širina Gaussovega filtra za glajenje drobnega šuma |
| Background scale | 0.15 | 0.06 – 0.30 | Širina Gaussovega filtra za odstranitev neenakomerne osvetlitve |
| Minimum spacing | 0.10 | 0.025 – 0.25 | Najmanjša dovoljena razdalja med vrhovi |
| Detection threshold | 0.9 | 0.2 – 3 | Zahtevana višina vrha v standardnih odklonih |

## Rezultati

### Povzetek

- **N**: število zaznanih optičnih ekstremov
- **m**: kotni način z največjo močjo v vzorcu intenzitete
- **b/a**: razmerje med malo in veliko osjo prilegane elipse

### Grafi

1. Izvirna fotografija z robom in vrhovi
2. Popravljena gladina in polmer analize
3. Zaznani vrhovi
4. Filtrirana intenziteta
5. Polarni prikaz (kot v odvisnosti od r/R)
6. Kotni močnostni spekter

### Stolpci v datoteki CSV

| Stolpec | Opis |
|---|---|
| `peak` | Zaporedna številka vrha, najmočnejši je prvi |
| `original_x_px`, `original_y_px` | Lega na izvirni fotografiji |
| `corrected_x_px`, `corrected_y_px` | Lega na popravljeni sliki |
| `r_over_R` | Radialna lega glede na polmer roba |
| `angle_deg` | Kot na popravljeni sliki, v nasprotni smeri urnega kazalca od osi +x |
| `N`, `m` | Povzetek, ponovljen v vsaki vrstici |

## Kako deluje

1. Točkam na robu se prilagodi elipsa, ki jo afina preslikava preslika v krog z R = 450 px.
2. Razlika dveh Gaussovih zameglitev izlušči strukture velikosti valovnega vzorca.
3. Ohranijo se lokalni maksimumi nad pragom, ob upoštevanju najmanjšega razmika.
4. Filtrirana slika se razvije v polarne koordinate, Fourierova transformacija po kotu pa se povpreči po polmerih v spekter.

## Omejitve

- Analiza temelji na svetlosti slike, ki je odvisna od osvetlitve in odbojev. Višine gladine ne meri.
- Popravek je afin, zato ne odpravi v celoti perspektivnega popačenja in popačenja leče.
- Popravljena slika je zavrtena glede na osi elipse, zato `angle_deg` ni kot na izvirni fotografiji. Absolutnih kotov med fotografijami ne primerjajte, ne da bi to upoštevali.
- Kot na polarnem prikazu narašča v smeri urnega kazalca na sliki, nasprotno kot `angle_deg` v datoteki CSV.
- **N** in **m** sta odvisna od izbranih nastavitev. Pri primerjavi fotografij uporabite enake nastavitve.

## Odpravljanje težav

- **»No circle found«**: kliknite bliže sredini ali rob označite ročno.
- **»Cannot read this photograph«**: preverite format datoteke. V sistemu Windows lahko OpenCV odpove tudi pri poteh z znaki, ki niso ASCII (npr. č, š, ž).