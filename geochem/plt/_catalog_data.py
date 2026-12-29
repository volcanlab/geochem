"""Descriptions, sources and option defaults for the table diagrams."""

# Family, title, summary, intended use and cautions.
_DIAGRAMS = {
    "TAS": (
        "classification",
        "TAS diagram",
        "Plot samples on a TAS diagram (Na2O + K2O against SiO2).",
        "Naming fresh volcanic rocks, or plutonic rocks with the scheme "
        "'cox_plutonic'.",
        [
            "Altered rocks, whose Na2O and K2O can have changed: see winchester_floyd.",
            "Plutonic rocks with the schemes 'lemaitre' and 'cox_volcanic'.",
            "Naming samples next to a boundary of the Cox schemes, which are "
            "approximate.",
        ],
    ),
    "R1R2": (
        "classification",
        "R1–R2",
        "Plot samples on the R1-R2 diagram of De la Roche et al. (1980).",
        "Classifying volcanic or plutonic rocks by major-element cations.",
        ["Using the volcanic names for plutonic samples or vice versa."],
    ),
    "jensen": (
        "classification",
        "Jensen cation plot",
        "Plot samples on the Jensen cation plot (Jensen, 1976).",
        "Comparing subalkaline volcanic rocks in cation proportions.",
        [
            "Classifying rocks outside the subalkaline volcanic suites "
            "represented by the fields."
        ],
    ),
    "winchester_floyd": (
        "classification",
        "Winchester–Floyd",
        "Plot samples on a diagram of Winchester and Floyd (1977).",
        "Comparing volcanic rocks by trace-element and oxide ratios.",
        ["Using a silica panel if alteration has changed silica."],
    ),
    "AFM": (
        "series",
        "AFM",
        "Plot samples on the AFM diagram, with the boundary of Irvine and "
        "Baragar (1971).",
        "Comparing iron enrichment trends in volcanic suites.",
        ["Inferring a suite trend from one analysis."],
    ),
    "K2O_SiO2": (
        "series",
        "K2O vs SiO2",
        "Plot samples on the K2O-SiO2 diagram.",
        "Comparing potassium series at a given silica content.",
        ["Treating the fields of different schemes as interchangeable."],
    ),
    "miyashiro": (
        "series",
        "Miyashiro",
        "Plot samples on the FeO*/MgO-SiO2 diagram of Miyashiro (1974).",
        "Comparing FeOT/MgO trends with silica.",
        ["Inferring an iron enrichment trend from a single composition."],
    ),
    "shand": (
        "granitoids",
        "Shand alumina saturation",
        "Plot samples on the Shand diagram (A/CNK-A/NK).",
        "Comparing molar alumina saturation indices.",
        ["Inferring mineral modes from bulk alumina saturation alone."],
    ),
    "pearce_cann": (
        "basalts",
        "Pearce–Cann",
        "Plot basalts on a diagram of Pearce and Cann (1973).",
        "Comparing basalt compositions with tectonic fields.",
        ["Applying the basalt fields outside 12 < CaO + MgO < 20 wt%."],
    ),
    "wood": (
        "basalts",
        "Wood",
        "Plot volcanic rocks on the diagram of Wood (1980).",
        "Comparing volcanic rocks in the Wood ternaries.",
        ["Assigning a unique tectonic origin from one ternary projection alone."],
    ),
    "meschede": (
        "basalts",
        "Meschede",
        "Plot basalts on the diagram of Meschede (1986).",
        "Comparing basalt affinities using Zr, Nb and Y.",
        ["Inferring a unique tectonic setting from this plot alone."],
    ),
    "shervais": (
        "basalts",
        "Shervais Ti–V",
        "Plot basalts on the Ti-V diagram of Shervais (1982).",
        "Examining Ti and V in basalts.",
        ["Using Ti/V alone to establish the tectonic origin of a basalt."],
    ),
    "cabanis": (
        "basalts",
        "Cabanis–Lecolle",
        "Plot basalts on the diagram of Cabanis and Lecolle (1989).",
        "Comparing basalt series using La, Y and Nb.",
        ["Treating a position as proof of crustal contamination."],
    ),
    "mullen": (
        "basalts",
        "Mullen",
        "Plot basalts and basaltic andesites on the diagram of Mullen (1983).",
        "Comparing basalts and basaltic andesites using minor oxides.",
        ["Applying the fields to rocks outside the 45–54 wt% SiO2 range."],
    ),
    "cr_y": (
        "basalts",
        "Cr vs Y",
        "Plot basalts on the Cr-Y diagram of Pearce (1982).",
        "Comparing basalts using Cr and Y.",
        ["Establishing the tectonic origin of a basalt from Cr and Y alone."],
    ),
    "tkp": (
        "basalts",
        "TiO2–K2O–P2O5",
        "Plot basalts on the TiO2-K2O-P2O5 diagram of Pearce et al. (1975).",
        "Comparing oceanic and non-oceanic basalt fields.",
        ["Altered, fractionated or alkaline basalts."],
    ),
    "taktip": (
        "basalts",
        "TAKTIP",
        "Plot continental basalts on the TAKTIP diagram.",
        "Comparing continental basalts with rift and plateau fields.",
        ["Using this comparison as a general rock classification."],
    ),
    "pearce_granite": (
        "granitoids",
        "Pearce granite diagrams",
        "Plot samples on a diagram of Pearce et al. (1984) for granites.",
        "Comparing trace-element patterns of granites with tectonic fields.",
        ["Assigning tectonic setting from one field alone."],
    ),
    "harris": (
        "granitoids",
        "Harris",
        "Plot granites on the diagram of Harris et al. (1986).",
        "Comparing granite compositions using Hf, Rb and Ta.",
        ["Treating field membership as proof of collision."],
    ),
    "la_yb": (
        "adakites",
        "Normalized La/Yb vs Yb",
        "Plot samples on the (La/Yb)N-YbN diagram of Martin (1986).",
        "Comparing chondrite-normalized La/Yb and Yb.",
        ["Inferring slab melting solely from a chondrite-normalized La/Yb signature."],
    ),
    "sr_y": (
        "adakites",
        "Sr/Y vs Y",
        "Plot samples on the Sr/Y-Y diagram of Defant and Drummond (1990).",
        "Screening for adakite-like Sr/Y signatures.",
        ["Inferring slab melting from Sr/Y alone."],
    ),
    "barker": (
        "normative",
        "Normative An–Ab–Or",
        "Plot granitoids on the normative An-Ab-Or diagram of Barker (1979).",
        "Comparing normative feldspar proportions in granitoids.",
        ["Reading normative feldspars as observed modes."],
    ),
    "streckeisen_lemaitre": (
        "normative",
        "Normative Q′(F′)–ANOR",
        "Plot rocks on the Q'(F')-ANOR diagram of Streckeisen and Le Maitre (1979).",
        "Approximating modal classification from a chemical norm.",
        ["Reporting the result as measured QAPF modes."],
    ),
    "qz_ab_or": (
        "normative",
        "Normative Q–Ab–Or",
        "Plot granitic rocks on the normative Q-Ab-Or diagram.",
        "Comparing granitic compositions with experimental reference points.",
        ["Reading pressure directly from a sample position."],
    ),
    "yoder_tilley": (
        "normative",
        "Basalt tetrahedron",
        "Plot basalts in the normative tetrahedron of Yoder and Tilley (1962).",
        "Comparing normative basalt compositions in two or three dimensions.",
        ["Equating normative minerals with observed phenocrysts."],
    ),
    "cmas": (
        "normative",
        "CMAS",
        "Plot rocks on a CMAS projection from olivine (O'Hara, 1968).",
        "Comparing projections from olivine in CMAS.",
        ["Treating a projection as a full bulk composition."],
    ),
    "scatter": (
        "general",
        "Scatter plot",
        "Plot one table column against another.",
        "Comparing two table variables.",
        ["Treating categorical text as numeric measurements."],
    ),
    "harker": (
        "general",
        "Harker diagrams",
        "Creates a Harker diagram (grid of scatter plots) for geochemical data.",
        "Comparing several variables against one common variable.",
        ["Assuming each panel contains the same samples when data are incomplete."],
    ),
    "ternary": (
        "general",
        "Ternary diagram",
        "Plot any three components on a ternary diagram.",
        "Comparing relative amounts of three components.",
        ["Comparing absolute totals from positions alone."],
    ),
    "spider": (
        "general",
        "Spider diagram",
        "Normalize the data and plot the spider diagram.",
        "Comparing multi-element or REE patterns, with the elements in ppm.",
        [
            "Values already normalized: use spiderplot.",
            "Reading a dashed line, an area or a value estimated from an "
            "oxide as a measurement.",
            "Reading an area as a statistical interval: it goes from the "
            "minimum to the maximum.",
        ],
    ),
    "piper": (
        "waters",
        "Piper diagram",
        "Plot water analyses on the Piper diagram (Piper, 1944).",
        "Classifying waters and comparing groups by the proportions of "
        "their major ions.",
        [
            "Comparing concentrations, which the diagram does not show: see stiff.",
            "Acid waters, in which H+, Al or Fe can be important.",
            "Waters with other important ions, such as NH4, which the diagram ignores.",
            "Taking a straight line of samples as a proof of mixing.",
        ],
    ),
    "stiff": (
        "waters",
        "Stiff diagrams",
        "Draw the Stiff diagram of each sample, in a grid with the same scale.",
        "Comparing major-ion concentrations as polygons.",
        ["Comparing polygon widths across different scales."],
    ),
    "cl_so4_hco3": (
        "waters",
        "Cl–SO4–HCO3",
        "Plot thermal waters on the triangle Cl-SO4-HCO3.",
        "Comparing thermal waters by major anions.",
        ["Using alkalinity as bicarbonate without checking carbonate."],
    ),
    "cl_li_b": (
        "waters",
        "Cl–Li–B",
        "Plot thermal waters on the triangle Cl/100 - Li - B/4.",
        "Comparing Cl, Li and B in thermal waters.",
        [
            "Inferring absolute solute concentrations from relative Cl, "
            "Li and B proportions."
        ],
    ),
    "na_k_mg": (
        "waters",
        "Na–K–Mg",
        "Plot thermal waters on the triangle Na-K-Mg of Giggenbach (1988).",
        "Assessing water–rock equilibrium in near-neutral thermal waters.",
        [
            "Interpreting temperatures uncritically in acid, very dilute "
            "or mixed waters."
        ],
    ),
}

_REFERENCES = {
    "lemaitre1989": {
        "citation": "Le Maitre, R. W., et al. (1989). A Classification "
        "of Igneous Rocks and Glossary of Terms. Blackwell, "
        "Oxford.",
        "doi": None,
    },
    "cox1979": {
        "citation": "Cox, K. G., Bell, J. D., and Pankhurst, R. J. (1979). "
        "The Interpretation of Igneous Rocks. George Allen and "
        "Unwin, London.",
        "doi": "10.1007/978-94-017-3373-1",
    },
    "wilson1989": {
        "citation": "Wilson, M. (1989). Igneous Petrogenesis: A Global "
        "Tectonic Approach. Unwin Hyman, London.",
        "doi": "10.1007/978-1-4020-6788-4",
    },
    "rollinson1993": {
        "citation": "Rollinson, H. R. (1993). Using Geochemical Data: "
        "Evaluation, Presentation, Interpretation. "
        "Longman, Harlow.",
        "doi": None,
    },
    "sun1989": {
        "citation": "Sun, S.-s., and McDonough, W. F. (1989). Chemical and "
        "isotopic systematics of oceanic basalts: implications "
        "for mantle composition and processes. Geological "
        "Society, London, Special Publications, 42, 313-345.",
        "doi": "10.1144/GSL.SP.1989.042.01.19",
    },
    "piper1944": {
        "citation": "Piper, A. M. (1944). A graphic procedure in the "
        "geochemical interpretation of water-analyses. "
        "Transactions, American Geophysical Union, 25, "
        "914-928.",
        "doi": "10.1029/TR025i006p00914",
    },
    "back1966": {
        "citation": "Back, W. (1966). Hydrochemical facies and ground-water "
        "flow patterns in northern part of Atlantic Coastal "
        "Plain. U.S. Geological Survey Professional Paper "
        "498-A.",
        "doi": "10.3133/pp498A",
    },
    "delaroche1980": {
        "citation": "De la Roche, H., Leterrier, J., Grandclaude, P., "
        "and Marchal, M. (1980). A classification of "
        "volcanic and plutonic rocks using R1R2-diagram "
        "and major-element analyses. Chemical Geology, 29, "
        "183-210.",
        "doi": "10.1016/0009-2541(80)90020-0",
    },
    "jensen1976": {
        "citation": "Jensen, L. S. (1976). A New Cation Plot for "
        "Classifying Subalkalic Volcanic Rocks. Ontario "
        "Division of Mines, Miscellaneous Paper 66.",
        "doi": None,
    },
    "winchester1977": {
        "citation": "Winchester, J. A., and Floyd, P. A. (1977). "
        "Geochemical discrimination of different magma "
        "series and their differentiation products using "
        "immobile elements. Chemical Geology, 20, "
        "325-343.",
        "doi": "10.1016/0009-2541(77)90057-2",
    },
    "irvine1971": {
        "citation": "Irvine, T. N., and Baragar, W. R. A. (1971). A guide "
        "to the chemical classification of the common "
        "volcanic rocks. Canadian Journal of Earth Sciences, "
        "8, 523-548.",
        "doi": "10.1139/e71-055",
    },
    "peccerillo1976": {
        "citation": "Peccerillo, A., and Taylor, S. R. (1976). "
        "Geochemistry of Eocene calc-alkaline volcanic "
        "rocks from the Kastamonu area, northern Turkey. "
        "Contributions to Mineralogy and Petrology, 58, "
        "63-81.",
        "doi": None,
    },
    "miyashiro1974": {
        "citation": "Miyashiro, A. (1974). Volcanic rock series in "
        "island arcs and active continental margins. "
        "American Journal of Science, 274, 321-355.",
        "doi": None,
    },
    "shand1927": {
        "citation": "Shand, S. J. (1927). Eruptive Rocks. Thomas Murby, London.",
        "doi": None,
    },
    "pearce1973": {
        "citation": "Pearce, J. A., and Cann, J. R. (1973). Tectonic "
        "setting of basic volcanic rocks determined using "
        "trace element analyses. Earth and Planetary Science "
        "Letters, 19, 290-300.",
        "doi": None,
    },
    "wood1980": {
        "citation": "Wood, D. A. (1980). The application of a Th-Hf-Ta "
        "diagram to problems of tectonomagmatic classification "
        "and to establishing the nature of crustal "
        "contamination of basaltic lavas of the British "
        "Tertiary volcanic province. Earth and Planetary "
        "Science Letters, 50, 11-30.",
        "doi": None,
    },
    "meschede1986": {
        "citation": "Meschede, M. (1986). A method of discriminating "
        "between different types of mid-ocean ridge basalts "
        "and continental tholeiites with the Nb-Zr-Y "
        "diagram. Chemical Geology, 56, 207-218.",
        "doi": None,
    },
    "shervais1982": {
        "citation": "Shervais, J. W. (1982). Ti-V plots and the "
        "petrogenesis of modern and ophiolitic lavas. Earth "
        "and Planetary Science Letters, 59, 101-118.",
        "doi": None,
    },
    "cabanis1989": {
        "citation": "Cabanis, B., and Lecolle, M. (1989). Le diagramme "
        "La/10-Y/15-Nb/8 : un outil pour la discrimination "
        "des séries volcaniques et la mise en évidence des "
        "processus de mélange et/ou de contamination "
        "crustale. Comptes Rendus de l'Académie des "
        "Sciences, Série II, 309, 2023-2029.",
        "doi": None,
    },
    "mullen1983": {
        "citation": "Mullen, E. D. (1983). MnO/TiO2/P2O5: a minor element "
        "discriminant for basaltic rocks of oceanic "
        "environments and its implications for petrogenesis. "
        "Earth and Planetary Science Letters, 62, 53-62.",
        "doi": None,
    },
    "pearce1982": {
        "citation": "Pearce, J. A. (1982). Trace element characteristics "
        "of lavas from destructive plate boundaries. In: "
        "Thorpe, R. S. (ed.), Andesites: Orogenic Andesites "
        "and Related Rocks. Wiley, Chichester, 525-548.",
        "doi": None,
    },
    "pearce1975": {
        "citation": "Pearce, T. H., Gorman, B. E., and Birkett, T. C. "
        "(1975). The TiO2-K2O-P2O5 diagram: a method of "
        "discriminating between oceanic and non-oceanic "
        "basalts. Earth and Planetary Science Letters, 24, "
        "419-426.",
        "doi": "10.1016/0012-821X(75)90149-1",
    },
    "chandrasekharam1978": {
        "citation": "Chandrasekharam, D., and Parthasarthy, A. "
        "(1978). Geochemical and tectonic studies on "
        "the coastal and inland Deccan Trap "
        "volcanics and a model for the evolution of "
        "Deccan Trap volcanism. Neues Jahrbuch für "
        "Mineralogie, Abhandlungen, 132, 214-229.",
        "doi": None,
    },
    "pearce1984": {
        "citation": "Pearce, J. A., Harris, N. B. W., and Tindle, A. G. "
        "(1984). Trace element discrimination diagrams for "
        "the tectonic interpretation of granitic rocks. "
        "Journal of Petrology, 25, 956-983.",
        "doi": None,
    },
    "harris1986": {
        "citation": "Harris, N. B. W., Pearce, J. A., and Tindle, A. G. "
        "(1986). Geochemical characteristics of "
        "collision-zone magmatism. In: Coward, M. P., and "
        "Ries, A. C. (eds.), Collision Tectonics. Geological "
        "Society, London, Special Publications, 19, 67-81.",
        "doi": None,
    },
    "martin1986": {
        "citation": "Martin, H. (1986). Effect of steeper Archean "
        "geothermal gradient on geochemistry of "
        "subduction-zone magmas. Geology, 14, 753-756.",
        "doi": None,
    },
    "defant1990": {
        "citation": "Defant, M. J., and Drummond, M. S. (1990). "
        "Derivation of some modern arc magmas by melting of "
        "young subducted lithosphere. Nature, 347, 662-665.",
        "doi": None,
    },
    "barker1979": {
        "citation": "Barker, F. (1979). Trondhjemite: definition, "
        "environment and hypotheses of origin. In: Barker, F. "
        "(ed.), Trondhjemites, Dacites, and Related Rocks. "
        "Elsevier, Amsterdam, 1-12.",
        "doi": None,
    },
    "streckeisen1979": {
        "citation": "Streckeisen, A., and Le Maitre, R. W. (1979). A "
        "chemical approximation to the modal QAPF "
        "classification of the igneous rocks. Neues "
        "Jahrbuch für Mineralogie, Abhandlungen, 136, "
        "169-206.",
        "doi": None,
    },
    "tuttle1958": {
        "citation": "Tuttle, O. F., and Bowen, N. L. (1958). Origin of "
        "granite in the light of experimental studies in the "
        "system NaAlSi3O8-KAlSi3O8-SiO2-H2O. Geological "
        "Society of America Memoir, 74.",
        "doi": None,
    },
    "yoder1962": {
        "citation": "Yoder, H. S., and Tilley, C. E. (1962). Origin of "
        "basalt magmas: an experimental study of natural and "
        "synthetic rock systems. Journal of Petrology, 3, "
        "342-532.",
        "doi": None,
    },
    "ohara1968": {
        "citation": "O'Hara, M. J. (1968). The bearing of phase equilibria "
        "studies in synthetic and natural systems on the "
        "origin and evolution of basic and ultrabasic rocks. "
        "Earth-Science Reviews, 4, 69-133.",
        "doi": None,
    },
    "stiff1951": {
        "citation": "Stiff, H. A., Jr. (1951). The interpretation of "
        "chemical water analysis by means of patterns. Journal "
        "of Petroleum Technology, 3(10), 15.",
        "doi": "10.2118/951376-G",
    },
    "giggenbach1991": {
        "citation": "Giggenbach, W. F. (1991). Chemical techniques in "
        "geothermal exploration. In: D'Amore, F. "
        "(coord.), Application of Geochemistry in "
        "Geothermal Reservoir Development. UNITAR/UNDP, "
        "119-144.",
        "doi": None,
    },
    "giggenbach1988": {
        "citation": "Giggenbach, W. F. (1988). Geothermal solute "
        "equilibria. Derivation of Na-K-Mg-Ca "
        "geoindicators. Geochimica et Cosmochimica Acta, "
        "52, 2749-2765.  Fig. 9, p. 2758; eqs. 24, 25 and "
        "28, p. 2761; maturity guideline, p. 2763.",
        "doi": "10.1016/0016-7037(88)90143-3",
    },
    "rickwood1989": {
        "citation": "Rickwood, P. C. (1989). Boundary lines within "
        "petrologic diagrams which use oxides of major and "
        "minor elements. Lithos, 22, 247-263.",
        "doi": None,
    },
    "jensen1982": {
        "citation": "Jensen, L. S., and Pyke, D. R. (1982). Komatiites in "
        "the Ontario portion of the Abitibi belt. In: Arndt, "
        "N. T., and Nisbet, E. G. (eds.), Komatiites. George "
        "Allen and Unwin, 147-157.",
        "doi": None,
    },
    "frost2001": {
        "citation": "Frost, B. R., et al. (2001). A geochemical "
        "classification for granitic rocks. Journal of "
        "Petrology, 42, 2033-2048.",
        "doi": None,
    },
    "chappell1974": {
        "citation": "Chappell, B. W., and White, A. J. R. (1974). Two "
        "contrasting granite types. Pacific Geology, 8, "
        "173-174.",
        "doi": None,
    },
    "maniar1989": {
        "citation": "Maniar, P. D., and Piccoli, P. M. (1989). Tectonic "
        "discrimination of granitoids. Geological Society of "
        "America Bulletin, 101, 635-643.",
        "doi": None,
    },
    "martin1999": {
        "citation": "Martin, H. (1999). Adakitic magmas: modern analogues "
        "of Archaean granitoids. Lithos, 46, 411-429.",
        "doi": None,
    },
    "mcdonough1995": {
        "citation": "McDonough, W. F., and Sun, S.-s. (1995). The "
        "composition of the Earth. Chemical Geology, 120, "
        "223-253.",
        "doi": None,
    },
    "nakamura1974": {
        "citation": "Nakamura, N. (1974). Determination of REE, Ba, Fe, "
        "Mg, Na and K in carbonaceous and ordinary "
        "chondrites. Geochimica et Cosmochimica Acta, 38, "
        "757-775.",
        "doi": None,
    },
    "oconnor1965": {
        "citation": "O'Connor, J. T. (1965). A classification for "
        "quartz-rich igneous rocks based on feldspar ratios. "
        "U.S. Geological Survey Professional Paper, 525-B, "
        "B79-B84.",
        "doi": None,
    },
    "thompson1984": {
        "citation": "Thompson, R. N. (1984). Dispatches from the basalt "
        "front. I. Experiments. Proceedings of the "
        "Geologists' Association, 95, 249-262.",
        "doi": None,
    },
    "hem1985": {
        "citation": "Hem, J. D. (1985). Study and interpretation of the "
        "chemical characteristics of natural water, 3rd ed. U.S. "
        "Geological Survey Water-Supply Paper 2254.",
        "doi": "10.3133/wsp2254",
    },
    "magana1999": {
        "citation": "Magaña, M. I. (1999), Geothermal Training Programme, "
        "Orkustofnun, Iceland, Reports 1999, number 7.",
        "doi": None,
    },
}

_PREPROCESSING = {
    "steps": [
        {
            "id": "strip_whitespace",
            "function": "geochem.preproc_strip_whitespace",
            "default": True,
            "summary": "Remove the spaces around the column names.",
        },
        {
            "id": "make_numeric",
            "function": "geochem.preproc_make_numeric_columns",
            "default": True,
            "summary": "Convert the recognized components to numbers. '<x' "
            "becomes x/2; any other text becomes missing, with a "
            "warning.",
        },
        {
            "id": "calculate_feot",
            "function": "geochem.preproc_calculate_feot",
            "default": True,
            "creates": "FeOT",
            "from": [["FeO", "Fe2O3"], ["FeO"], ["Fe2O3"]],
            "summary": "FeOT = FeO + 0.8998 Fe2O3, only in the samples where "
            "FeOT is missing or zero. Creates FeOT even without "
            "iron columns; unavailable totals stay missing.",
        },
    ],
    "always": [
        {
            "id": "impossible_values",
            "summary": "Negative and infinite concentrations are taken as "
            "missing, with a warning.",
        },
        {"id": "exact_names", "summary": "Column names are exact and case-sensitive."},
        {"id": "units_not_checked", "summary": "Wrong units are not detected."},
        {
            "id": "input_not_modified",
            "summary": "The diagrams do not modify the table. The "
            "preprocessing steps do.",
        },
        {
            "id": "missing_group",
            "summary": "Missing or blank group values join Others, in gray, "
            "last in the legend.",
        },
        {
            "id": "detection_limit",
            "summary": "Numeric preprocessing replaces '<x' by half the "
            "limit. Water diagrams have their own censored "
            "setting.",
        },
        {
            "id": "closure_fallback",
            "summary": "Incomplete essential oxides keep original values "
            "for major-element closure, with a warning. A zero "
            "total cannot be normalized.",
        },
    ],
}

_SPIDER_OPTIONS = [
    {
        "name": "elements",
        "type": "elements",
        "required": True,
        "min_items": 1,
        "suggested": ["trace", "REE"],
        "summary": "Elements to plot, in the order of the axis. The choices have a "
        "normalization value.",
    },
    {
        "name": "norm",
        "type": "choice",
        "choices": [
            {"value": "chondrite", "title": "C1 chondrite"},
            {"value": "mantle", "title": "Primitive mantle"},
            {"value": "nmorb", "title": "N-type MORB"},
            {"value": "oib", "title": "Average ocean island basalt"},
        ],
        "summary": "Reference composition of Sun and McDonough (1989).",
    },
    {
        "name": "drop_nonpositive",
        "type": "boolean",
        "when": {"opt.as_reported": {"in": [False]}},
        "summary": "Take zeros as missing, since a logarithmic axis cannot show them.",
    },
    {
        "name": "drop_empty",
        "type": "boolean",
        "when": {"opt.as_reported": {"in": [False]}},
        "summary": "Leave out of the axis the elements without any valid value.",
    },
    {
        "name": "bridge_gaps",
        "type": "boolean",
        "when": {"opt.as_reported": {"in": [False]}},
        "summary": "Join with a dashed line the values at both sides of missing "
        "elements.",
    },
    {
        "name": "max_gap",
        "type": "integer",
        "nullable": True,
        "min": 0,
        "when": {"opt.bridge_gaps": {"in": [True]}, "opt.as_reported": {"in": [False]}},
        "summary": "Largest number of consecutive missing elements to join. If null, "
        "all the gaps.",
    },
    {
        "name": "calc_from_oxides",
        "type": "boolean",
        "when": {"opt.as_reported": {"in": [False]}},
        "summary": "Estimate K, Ti and P (ppm) from K2O, TiO2 and P2O5 (wt%) where "
        "they are not measured.",
    },
    {
        "name": "dropna",
        "type": "boolean",
        "when": {"opt.as_reported": {"in": [False]}},
        "summary": "Plot only the samples with a value for every element on the axis.",
    },
    {
        "name": "as_reported",
        "type": "boolean",
        "summary": "Turn off all the adjustments. Negative and infinite values are "
        "still missing.",
    },
    {
        "name": "report",
        "type": "boolean",
        "summary": "Print what was done. Negative and infinite values are always "
        "reported.",
    },
    {
        "name": "mode",
        "type": "choice",
        "per_group": True,
        "choices": [
            {"value": "samples", "title": "A line for each sample"},
            {
                "value": "area",
                "title": "Area from the minimum to the maximum of each group",
            },
            {"value": "both", "title": "Area with a thin line for each sample"},
        ],
        "summary": "What to draw.",
    },
    {"name": "title", "type": "text", "summary": "Title of the axes."},
    {
        "name": "groupby",
        "type": "column",
        "nullable": True,
        "when": {"fmt.fmt_plt": {"in": [None]}},
        "summary": "Column used to color the samples and to separate the areas. It "
        "always adds a legend.",
    },
    {
        "name": "colors",
        "type": "group_colors",
        "nullable": True,
        "requires": {"fmt.groupby": {"not_in": [None]}, "fmt.fmt_plt": {"in": [None]}},
        "summary": "Colors of some groups: {group: color} or {group: {'area': color, "
        "'line': color}}.",
    },
    {
        "name": "markers",
        "type": "marker_list",
        "nullable": True,
        "when": {"fmt.mode": {"not_in": ["area"]}, "fmt.fmt_plt": {"in": [None]}},
        "summary": "Markers, used in turn. If null, 15 different ones, or small dots "
        "in the mode 'both'.",
    },
    {
        "name": "markersize",
        "type": "number",
        "nullable": True,
        "when": {"fmt.mode": {"not_in": ["area"]}, "fmt.fmt_plt": {"in": [None]}},
        "summary": "Marker size, in points. If null, 6, or 4 in the mode 'both'.",
    },
    {
        "name": "fmt_plt",
        "type": "line_properties",
        "nullable": True,
        "summary": "Matplotlib line properties for all the samples, instead of the "
        "colors and the groups.",
    },
    {
        "name": "label",
        "type": "text",
        "nullable": True,
        "summary": "Label of the samples drawn with fmt_plt, or of the area without "
        "groups. The function does not add a legend for it.",
    },
    {
        "name": "note",
        "type": "boolean",
        "summary": "Explain under the axes the areas, dashed lines and hollow markers, "
        "if there are any.",
    },
    {"name": "show", "type": "boolean", "summary": "Call plt.show() at the end."},
]

_WATER_OPTIONS = [
    {
        "name": "units",
        "type": "choice",
        "summary": "Units of the table. Wrong units are not detected.",
    },
    {
        "name": "censored",
        "type": "choice",
        "summary": "Values below the detection limit, written as '<x'.",
    },
    {
        "name": "tolerance",
        "type": "number",
        "nullable": True,
        "above": 0,
        "summary": "Charge balance error, in %, over which the samples are reported. "
        "If null, it is not checked.",
    },
    {
        "name": "drop_unbalanced",
        "type": "boolean",
        "requires": {"opt.tolerance": {"not_in": [None]}},
        "summary": "Leave out the samples with an error over the tolerance.",
    },
    {
        "name": "dropna",
        "type": "boolean",
        "when": {"fmt.linestyle": {"not_in": [""]}},
        "summary": "Leave out the samples that cannot be plotted. If false, they are "
        "gaps in the line.",
    },
    {
        "name": "report",
        "type": "boolean",
        "summary": "Print the messages about the samples. Negative and infinite values "
        "are always reported.",
    },
]

_TAS_REFERENCES = [
    {
        "id": "lemaitre1989",
        "role": "diagram",
        "when": {"opt.scheme": {"in": ["lemaitre"]}},
    },
    {
        "id": "cox1979",
        "role": "diagram",
        "when": {"opt.scheme": {"in": ["cox_volcanic", "cox_plutonic"]}},
    },
    {
        "id": "wilson1989",
        "role": "adaptation",
        "when": {"opt.scheme": {"in": ["cox_plutonic"]}},
    },
    {
        "id": "rollinson1993",
        "role": "boundaries",
        "when": {"opt.scheme": {"in": ["cox_volcanic", "cox_plutonic"]}},
    },
]

_PIPER_REFERENCES = [
    {"id": "piper1944", "role": "diagram"},
    {"id": "back1966", "role": "boundaries", "when": {"fmt.facies": {"in": [True]}}},
]

_FMT_TAS = {
    "abbrev": False,
    "groupby": None,
    "marker": "o",
    "linestyle": "",
    "ms": 6,
    "legend": True,
    "grid": False,
    "show": True,
}

_FMT_XY = {
    "groupby": None,
    "marker": "o",
    "linestyle": "",
    "ms": 6,
    "legend": True,
    "show": True,
    "grid": True,
}

_FMT_TRIANGLE = {
    "groupby": None,
    "marker": "o",
    "linestyle": "",
    "ms": 6,
    "legend": True,
    "show": True,
    "vertsize": 12,
}

_FMT_AFM = {
    "verts": ["A", "F", "M"],
    "vertsize": 12,
    "groupby": None,
    "marker": "o",
    "linestyle": "",
    "ms": 6,
    "fmt_plt": None,
    "fmt_str": None,
    "legend": True,
    "show": True,
}

_FMT_SHAND = {
    "groupby": None,
    "marker": "o",
    "linestyle": "",
    "ms": 6,
    "legend": True,
    "show": True,
    "grid": True,
    "is_line": False,
}

_FMT_TI_ZR = {
    "groupby": None,
    "marker": "o",
    "linestyle": "",
    "ms": 6,
    "legend": True,
    "show": True,
    "vertsize": 12,
    "grid": True,
}

_FMT_NO_GRID = {
    "groupby": None,
    "marker": "o",
    "linestyle": "",
    "ms": 6,
    "legend": True,
    "grid": False,
    "show": True,
}

_FMT_GRANITE = {
    "groupby": None,
    "marker": "o",
    "linestyle": "",
    "ms": 6,
    "legend": True,
    "show": True,
    "minima": ["H2O", "dry"],
    "vertsize": 12,
}

_FMT_HARKER = {
    "legend_loc": "lower center",
    "legend_bbox_to_anchor": [0.5, 0.0],
    "legend_ncol": None,
    "groupby": None,
    "marker": "o",
    "linestyle": "",
    "ms": 6,
    "legend": True,
    "grid": True,
    "show": True,
}

_FMT_TERNARY = {
    "verts": None,
    "vertsize": 12,
    "triangle": True,
    "groupby": None,
    "marker": "o",
    "linestyle": "",
    "ms": 6,
    "legend": True,
    "show": True,
}

_FMT_SPIDER = {
    "mode": "samples",
    "groupby": None,
    "colors": None,
    "markers": None,
    "markersize": None,
    "fmt_plt": None,
    "label": None,
    "note": True,
    "show": True,
}

_FMT_PIPER = {
    "groupby": None,
    "marker": "o",
    "linestyle": "",
    "ms": 6,
    "legend": True,
    "show": True,
    "facies": False,
    "grid": True,
    "vertsize": 10,
}

_FMT_STIFF = {
    "label": None,
    "groupby": None,
    "scale": "common",
    "ncols": 3,
    "labelsize": 9,
    "fmt_plt": None,
    "legend": True,
    "show": True,
}

_FMT_ANIONS = {
    "groupby": None,
    "marker": "o",
    "linestyle": "",
    "ms": 6,
    "legend": True,
    "show": True,
    "verts": ["SO$_4$", "Cl", "HCO$_3$"],
    "labels": True,
    "vertsize": 12,
}

_FMT_TRACES = {
    "groupby": None,
    "marker": "o",
    "linestyle": "",
    "ms": 6,
    "legend": True,
    "show": True,
    "verts": ["Li", "Cl/100", "B/4"],
    "vertsize": 12,
}

_FMT_EQUILIBRIUM = {
    "groupby": None,
    "marker": "o",
    "linestyle": "",
    "ms": 6,
    "legend": True,
    "show": True,
    "isotherms": False,
    "verts": ["K/100", "Na/1000", "Mg$^{1/2}$"],
    "vertsize": 12,
    "temperatures": [
        80,
        100,
        120,
        140,
        160,
        180,
        200,
        220,
        240,
        260,
        280,
        300,
        320,
        340,
    ],
    "labels": True,
}

_OPT_TAS = {"closure": True, "dropna": True, "scheme": "lemaitre"}

_OPT_R1R2 = {"closure": False, "dropna": True}

_OPT_DROPNA = {"dropna": True}

_OPT_CLOSURE = {"closure": True, "dropna": True}

_OPT_AFM = {"closure": True, "dropna": True, "I&B71": True}

_OPT_SHAND = {"apatite": False, "dropna": True}

_OPT_BASALT = {"basalt_range": False, "dropna": True}

_OPT_CHONDRITE = {"normalization": "N74", "dropna": True}

_OPT_BARKER = {
    "iron": None,
    "minor_as_zero": False,
    "quartz_rich": False,
    "dropna": True,
}

_OPT_NORM = {"iron": None, "minor_as_zero": False, "dropna": True}

_OPT_GRANITE = {"iron": None, "minor_as_zero": False, "granitic": False, "dropna": True}

_OPT_SCATTER = {"dropna": True, "report": True}

_OPT_HARKER = {"dropna": True, "report": True, "fe2_fraction": 1.0}

_OPT_TERNARY = {"factors": [1, 1, 1], "dropna": True, "report": True}

_OPT_SPIDER = {
    "dropna": False,
    "drop_nonpositive": True,
    "drop_empty": True,
    "bridge_gaps": True,
    "max_gap": None,
    "calc_from_oxides": False,
    "as_reported": False,
    "report": True,
}

_OPT_PIPER = {
    "units": "mg/L",
    "censored": "half",
    "tolerance": 5,
    "drop_unbalanced": False,
    "dropna": True,
    "report": True,
}

_OPT_STIFF = {
    "units": "mg/L",
    "censored": "half",
    "tolerance": 5,
    "drop_unbalanced": False,
    "report": True,
}

_OPT_WATER = {"censored": "half", "dropna": True, "report": True}

_OPT_TRACES = {
    "trace_units": "mg/L",
    "censored": "half",
    "dropna": True,
    "report": True,
}

# Each variant: title, format and processing defaults. A dash means no variant.
_DEFAULTS = {
    "TAS": {
        "lemaitre": ("TAS diagram (Le Maitre et al., 1989)", _FMT_TAS, _OPT_TAS),
        "cox_volcanic": ("TAS diagram (Cox et al., 1979)", _FMT_TAS, _OPT_TAS),
        "cox_plutonic": (
            "TAS diagram for plutonic rocks\n(Cox et al., 1979; Wilson, 1989)",
            _FMT_TAS,
            _OPT_TAS,
        ),
    },
    "R1R2": {
        "volcanic": (
            "R$_1$-R$_2$ diagram for volcanic rocks (De la Roche et al., 1980)",
            _FMT_XY,
            _OPT_R1R2,
        ),
        "plutonic": (
            "R$_1$-R$_2$ diagram for plutonic rocks (De la Roche et al., 1980)",
            _FMT_XY,
            _OPT_R1R2,
        ),
    },
    "jensen": {
        "-": (
            "Jensen cation plot (Jensen, 1976; Jensen and Pyke, 1982)",
            _FMT_TRIANGLE,
            _OPT_DROPNA,
        ),
    },
    "winchester_floyd": {
        "Zr/TiO2-Nb/Y": (
            "Zr/TiO$_2$-Nb/Y diagram (Winchester and Floyd, 1977)",
            _FMT_XY,
            _OPT_CLOSURE,
        ),
        "SiO2-Nb/Y": (
            "SiO$_2$-Nb/Y diagram (Winchester and Floyd, 1977)",
            _FMT_XY,
            _OPT_CLOSURE,
        ),
        "SiO2-Zr/TiO2": (
            "SiO$_2$-Zr/TiO$_2$ diagram (Winchester and Floyd, 1977)",
            _FMT_XY,
            _OPT_CLOSURE,
        ),
    },
    "AFM": {
        "-": ("", _FMT_AFM, _OPT_AFM),
    },
    "K2O_SiO2": {
        "peccerillo": (
            "K$_2$O-SiO$_2$ diagram (Peccerillo and Taylor, 1976)",
            _FMT_XY,
            _OPT_CLOSURE,
        ),
        "lemaitre": (
            "K$_2$O-SiO$_2$ diagram (Le Maitre et al., 1989)",
            _FMT_XY,
            _OPT_CLOSURE,
        ),
        "rickwood": ("K$_2$O-SiO$_2$ diagram (Rickwood, 1989)", _FMT_XY, _OPT_CLOSURE),
    },
    "miyashiro": {
        "-": ("FeO*/MgO-SiO$_2$ diagram (Miyashiro, 1974)", _FMT_XY, _OPT_CLOSURE),
    },
    "shand": {
        "-": ("Shand diagram (Maniar and Piccoli, 1989)", _FMT_SHAND, _OPT_SHAND),
    },
    "pearce_cann": {
        "Ti-Zr-Y": (
            "Ti-Zr-Y diagram for basalts (Pearce and Cann, 1973)",
            _FMT_TRIANGLE,
            _OPT_BASALT,
        ),
        "Ti-Zr-Sr": (
            "Ti-Zr-Sr diagram for basalts (Pearce and Cann, 1973)",
            _FMT_TRIANGLE,
            _OPT_BASALT,
        ),
        "Ti-Zr": (
            "Ti-Zr diagram for basalts (Pearce and Cann, 1973)",
            _FMT_TI_ZR,
            _OPT_BASALT,
        ),
    },
    "wood": {
        "Th-Hf-Ta": ("Th-Hf-Ta diagram (Wood, 1980)", _FMT_TRIANGLE, _OPT_DROPNA),
        "Th-Zr-Nb": ("Th-Zr-Nb diagram (Wood, 1980)", _FMT_TRIANGLE, _OPT_DROPNA),
    },
    "meschede": {
        "-": ("Zr-Nb-Y diagram (Meschede, 1986)", _FMT_TRIANGLE, _OPT_DROPNA),
    },
    "shervais": {
        "-": ("Ti-V diagram (Shervais, 1982)", _FMT_XY, _OPT_DROPNA),
    },
    "cabanis": {
        "-": (
            "La-Y-Nb diagram (Cabanis and Lecolle, 1989)",
            _FMT_TRIANGLE,
            _OPT_DROPNA,
        ),
    },
    "mullen": {
        "-": ("MnO-TiO2-P2O5 diagram (Mullen, 1983)", _FMT_TRIANGLE, _OPT_DROPNA),
    },
    "cr_y": {
        "-": ("Cr-Y diagram (Pearce, 1982)", _FMT_XY, _OPT_DROPNA),
    },
    "tkp": {
        "-": (
            "TiO2-K2O-P2O5 diagram (Pearce et al., 1975)",
            _FMT_TRIANGLE,
            _OPT_DROPNA,
        ),
    },
    "taktip": {
        "-": (
            "TAKTIP diagram (Chandrasekharam and Parthasarthy, 1978)",
            _FMT_NO_GRID,
            _OPT_DROPNA,
        ),
    },
    "pearce_granite": {
        "Nb-Y": (
            "Nb-Y diagram for granites (Pearce et al., 1984)",
            _FMT_XY,
            _OPT_DROPNA,
        ),
        "Ta-Yb": (
            "Ta-Yb diagram for granites (Pearce et al., 1984)",
            _FMT_XY,
            _OPT_DROPNA,
        ),
        "Rb-(Y+Nb)": (
            "Rb-(Y+Nb) diagram for granites (Pearce et al., 1984)",
            _FMT_XY,
            _OPT_DROPNA,
        ),
        "Rb-(Yb+Ta)": (
            "Rb-(Yb+Ta) diagram for granites (Pearce et al., 1984)",
            _FMT_XY,
            _OPT_DROPNA,
        ),
    },
    "harris": {
        "-": ("Hf-Rb-Ta diagram (Harris et al., 1986)", _FMT_TRIANGLE, _OPT_DROPNA),
    },
    "la_yb": {
        "-": ("(La/Yb)$_N$-Yb$_N$ diagram (Martin, 1986)", _FMT_XY, _OPT_CHONDRITE),
    },
    "sr_y": {
        "-": ("Sr/Y-Y diagram (after Martin, 1999)", _FMT_XY, _OPT_DROPNA),
    },
    "barker": {
        "-": ("Normative An-Ab-Or diagram (Barker, 1979)", _FMT_TRIANGLE, _OPT_BARKER),
    },
    "streckeisen_lemaitre": {
        "-": ("Q'(F')-ANOR (Streckeisen and Le Maitre, 1979)", _FMT_NO_GRID, _OPT_NORM),
    },
    "qz_ab_or": {
        "-": ("Normative Q-Ab-Or diagram", _FMT_GRANITE, _OPT_GRANITE),
    },
    "yoder_tilley": {
        "3D": ("Basalt tetrahedron (Yoder and Tilley, 1962)", _FMT_TRIANGLE, _OPT_NORM),
        "2D": ("Normative basalt triangles (Thompson, 1984)", _FMT_TRIANGLE, _OPT_NORM),
    },
    "cmas": {
        "CS-MS-A": (
            "CMAS projection from olivine (O'Hara, 1968)",
            _FMT_TRIANGLE,
            _OPT_NORM,
        ),
        "Ne-Di-Qz": (
            "CMAS projection from olivine: Ne-Di-Qz",
            _FMT_TRIANGLE,
            _OPT_NORM,
        ),
    },
    "scatter": {
        "-": ("Y vs X", _FMT_XY, _OPT_SCATTER),
    },
    "harker": {
        "-": ("Harker Diagrams", _FMT_HARKER, _OPT_HARKER),
    },
    "ternary": {
        "-": ("", _FMT_TERNARY, _OPT_TERNARY),
    },
    "spider": {
        "-": ("", _FMT_SPIDER, _OPT_SPIDER),
    },
    "piper": {
        "-": ("Piper diagram", _FMT_PIPER, _OPT_PIPER),
    },
    "stiff": {
        "-": ("Stiff diagrams", _FMT_STIFF, _OPT_STIFF),
    },
    "cl_so4_hco3": {
        "-": ("Cl-SO$_4$-HCO$_3$ diagram", _FMT_ANIONS, _OPT_WATER),
    },
    "cl_li_b": {
        "-": ("Cl-Li-B diagram", _FMT_TRACES, _OPT_TRACES),
    },
    "na_k_mg": {
        "-": ("Na-K-Mg diagram (Giggenbach, 1988)", _FMT_EQUILIBRIUM, _OPT_WATER),
    },
}


_REFERENCE_RULES = {
    "R1R2": [{"id": "delaroche1980", "role": "diagram"}],
    "jensen": [
        {"id": "jensen1976", "role": "diagram"},
        {"id": "jensen1982", "role": "boundaries"},
    ],
    "winchester_floyd": [{"id": "winchester1977", "role": "diagram"}],
    "AFM": [
        {
            "id": "irvine1971",
            "role": "boundaries",
            "when": {"opt.I&B71": {"in": [True]}},
        }
    ],
    "K2O_SiO2": [
        {
            "id": "lemaitre1989",
            "role": "diagram",
            "when": {"arg.scheme": {"in": ["lemaitre"]}},
        },
        {
            "id": "peccerillo1976",
            "role": "diagram",
            "when": {"arg.scheme": {"in": ["peccerillo"]}},
        },
        {
            "id": "rickwood1989",
            "role": "diagram",
            "when": {"arg.scheme": {"in": ["rickwood"]}},
        },
    ],
    "miyashiro": [{"id": "miyashiro1974", "role": "diagram"}],
    "shand": [
        {"id": "shand1927", "role": "diagram"},
        {"id": "maniar1989", "role": "diagram"},
        {
            "id": "chappell1974",
            "role": "boundaries",
            "when": {"fmt.is_line": {"in": [True]}},
        },
        {
            "id": "frost2001",
            "role": "correction",
            "when": {"opt.apatite": {"in": [True]}},
        },
    ],
    "pearce_cann": [{"id": "pearce1973", "role": "diagram"}],
    "wood": [{"id": "wood1980", "role": "diagram"}],
    "meschede": [{"id": "meschede1986", "role": "diagram"}],
    "shervais": [{"id": "shervais1982", "role": "diagram"}],
    "cabanis": [{"id": "cabanis1989", "role": "diagram"}],
    "mullen": [{"id": "mullen1983", "role": "diagram"}],
    "cr_y": [{"id": "pearce1982", "role": "diagram"}],
    "tkp": [{"id": "pearce1975", "role": "diagram"}],
    "taktip": [{"id": "chandrasekharam1978", "role": "diagram"}],
    "pearce_granite": [{"id": "pearce1984", "role": "diagram"}],
    "harris": [{"id": "harris1986", "role": "diagram"}],
    "la_yb": [
        {"id": "martin1986", "role": "diagram"},
        {
            "id": "nakamura1974",
            "role": "normalization_values",
            "when": {"opt.normalization": {"in": ["N74"]}},
        },
        {
            "id": "mcdonough1995",
            "role": "normalization_values",
            "when": {"opt.normalization": {"in": ["MS95"]}},
        },
        {
            "id": "sun1989",
            "role": "normalization_values",
            "when": {"opt.normalization": {"in": ["SM89"]}},
        },
    ],
    "sr_y": [
        {"id": "defant1990", "role": "diagram"},
        {"id": "martin1999", "role": "adaptation"},
    ],
    "barker": [
        {"id": "barker1979", "role": "diagram"},
        {"id": "oconnor1965", "role": "boundaries"},
    ],
    "streckeisen_lemaitre": [{"id": "streckeisen1979", "role": "diagram"}],
    "qz_ab_or": [
        {"id": "tuttle1958", "role": "diagram"},
        {"id": "rollinson1993", "role": "reference_points"},
    ],
    "yoder_tilley": [
        {"id": "yoder1962", "role": "diagram"},
        {
            "id": "thompson1984",
            "role": "projection",
            "when": {"arg.kind": {"in": ["2D"]}},
        },
    ],
    "cmas": [{"id": "ohara1968", "role": "diagram"}],
    "spider": [{"id": "sun1989", "role": "normalization_values"}],
    "stiff": [
        {"id": "stiff1951", "role": "diagram"},
        {"id": "hem1985", "role": "ion_order"},
    ],
    "cl_so4_hco3": [
        {"id": "giggenbach1991", "role": "indirect_source"},
        {"id": "magana1999", "role": "vertices"},
    ],
    "cl_li_b": [
        {"id": "giggenbach1991", "role": "indirect_source"},
        {"id": "magana1999", "role": "vertices"},
    ],
    "na_k_mg": [{"id": "giggenbach1988", "role": "diagram"}],
}
_REFERENCE_RULES.update(TAS=_TAS_REFERENCES, piper=_PIPER_REFERENCES)

_CHOICE_LABELS = {
    "volcanic": "Volcanic rocks",
    "plutonic": "Plutonic rocks",
    "lemaitre": "Le Maitre et al. (1989)",
    "rickwood": "Rickwood (1989)",
    "peccerillo": "Peccerillo and Taylor (1976)",
    "cox_volcanic": "Volcanic rocks, Cox et al. (1979)",
    "cox_plutonic": "Plutonic rocks, Cox et al. (1979) adapted by Wilson (1989)",
    "lemaitre_volcanic": "Volcanic rocks, Le Maitre (1976)",
    "lemaitre_plutonic": "Plutonic rocks, Le Maitre (1976)",
    "N74": "Nakamura (1974)",
    "SM89": "Sun and McDonough (1989)",
    "MS95": "McDonough and Sun (1995)",
    "half": "Take '<x' as x/2",
    "missing": "Take '<x' as missing",
    "mg/L": "Milligrams per liter",
    "meq/L": "Milliequivalents per liter",
    "ug/L": "Micrograms per liter",
    "sample": "Separate scale per sample",
    "common": "Common scale",
    "3D": "Three-dimensional tetrahedron",
    "2D": "Unfolded tetrahedron",
    "H2O": "With water",
    "dry": "Dry system",
    "An": "Anorthite piercing points",
    "F": "With water and fluorine",
    "CS-MS-A": "CaSiO3, MgSiO3 and Al2O3",
    "Ne-Di-Qz": "Ne equivalent, diopside and quartz",
}

_FIELD_RULES = {
    "abbrev": {"when": {"opt.scheme": {"in": ["lemaitre"]}}},
    "fe2_fraction": {
        "above": 0,
        "max": 1,
        "when": {"arg.x_col": {"in": ["Mg#", "#Mg"]}},
    },
    "columns": {"min_items": 3, "max_items": 3},
    "verts": {"min_items": 3, "max_items": 3},
    "factors": {"min_items": 3, "max_items": 3, "above": 0},
    "ncols": {"min": 1},
    "temperatures": {"min": 60, "max": 340, "nullable": True},
    "isotherms": {"when": {"fmt.temperatures": {"not_in": [None, []]}}},
    "minima": {"nullable": True},
    "normalization": {"custom": {"keys": ["La", "Yb"], "above": 0}},
    "trace_units": {"unit_of": ["Li", "B"]},
    "iron": {"custom": {"type": "number_or_list", "min": 0}},
    "scale": {"custom": {"type": "number", "above": 0}},
}

_PLOT_RULES = {
    ("harker", "legend"): dict(
        ignored=True, summary="Grouped panels share a figure legend."
    ),
    ("harker", "x_col"): dict(summary="Mg# or #Mg can be calculated if absent."),
    ("scatter", "title"): dict(
        default_template="{arg.y_col} vs {arg.x_col}",
        summary="Defaults to y_col vs x_col.",
    ),
    ("AFM", "closure"): dict(
        ignored=True, summary="Closure does not change AFM proportions."
    ),
    ("AFM", "dropna"): dict(
        when={"effective.linestyle": {"not_in": ["", "None", "none", " "]}},
        depends_on=["fmt.fmt_str", "fmt.fmt_plt", "fmt.linestyle"],
        summary="Dropping gaps only affects lines. fmt_str takes "
        "precedence, then fmt_plt (linestyle or ls), then linestyle.",
    ),
    ("pearce_cann", "grid"): dict(when={"arg.kind": {"in": ["Ti-Zr"]}}),
    ("stiff", "label"): dict(
        summary="Column for panel names; null uses Sample if "
        "present, then the row index.",
        fallback_column="Sample",
    ),
    **{
        ("AFM", k): dict(when={"fmt.fmt_str": {"in": [None]}})
        for k in ("marker", "linestyle", "fmt_plt")
    },
    **{
        ("ternary", k): dict(when={"fmt.triangle": {"in": [True]}})
        for k in ("verts", "vertsize")
    },
}
