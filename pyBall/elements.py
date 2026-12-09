
index_Z = 0
index_symbol = 1
index_period = 2
index_group = 3
index_shell = 4
index_name = 5
index_Rcov = 6
index_Rvdw = 7
index_color = 8
index_val_elec = 9
index_mass = 10

ELEMENTS = [
#        Z                Symbol             period              group             shell                name                   radius cov.    vdW.            color     val.elec   mass
[        1         ,        "H"        ,        1        ,        1        ,        "s"        ,        "Hydrogen"           ,       0.365,   1.487     ,    '#AFAFAF'  , 1 , 1.008 ]  ,
[        2         ,        "He"       ,        1        ,        0        ,        "s"        ,        "Helium"             ,       0.320,   1.481     ,    '#FFC0CB'  , 2 , 4.003 ]  ,
[        3         ,        "Li"       ,        2        ,        1        ,        "s"        ,        "Lithium"            ,       1.395,   2.0       ,    '#B22222'  , 1 , 6.941 ]  ,
[        4         ,        "Be"       ,        2        ,        2        ,        "s"        ,        "Beryllium"          ,       0.975,   2.0       ,    '#FF1493'  , 2 , 9.012 ]  ,
[        5         ,        "B"        ,        2        ,        3        ,        "p"        ,        "Boron"              ,       0.835,   2.08      ,    '#00FF00'  , 3 , 10.81 ]  ,
[        6         ,        "C"        ,        2        ,        4        ,        "p"        ,        "Carbon"             ,       0.735,   1.908     ,    '#303030'  , 4 , 12.01 ]  ,
[        7         ,        "N"        ,        2        ,        5        ,        "p"        ,        "Nitrogen"           ,       0.700,   1.78      ,    '#5F5FFF'  , 5 , 14.01 ]  ,
[        8         ,        "O"        ,        2        ,        6        ,        "p"        ,        "Oxygen"             ,       0.665,   1.661     ,    '#F00000'  , 6 , 16.00 ]  ,
[        9         ,        "F"        ,        2        ,        7        ,        "p"        ,        "Fluorine"           ,       0.605,   1.75      ,    '#DAA520'  , 7 , 19.00 ]  ,
[        10        ,        "Ne"       ,        2        ,        0        ,        "p"        ,        "Neon"               ,       0.690,   1.543     ,    '#FF1493'  , 8 , 20.18 ]  ,
[        11        ,        "Na"       ,        3        ,        1        ,        "s"        ,        "Sodium"             ,       1.670,   2.77      ,    '#0000FF'  , 1 , 22.99 ]  ,
[        12        ,        "Mg"       ,        3        ,        2        ,        "s"        ,        "Magnesium"          ,       1.400,   2.42      ,    '#228B22'  , 2 , 24.31 ]  ,
[        13        ,        "Al"       ,        3        ,        3        ,        "p"        ,        "Aluminium"          ,       1.215,   2.40      ,    '#808090'  , 3 , 26.98 ]  ,
[        14        ,        "Si"       ,        3        ,        4        ,        "p"        ,        "Silicon"            ,       1.105,   1.9       ,    '#DAA520'  , 4 , 28.09 ]  ,
[        15        ,        "P"        ,        3        ,        5        ,        "p"        ,        "Phosphorus"         ,       1.030,   2.1       ,    '#FFA500'  , 5 , 30.97 ]  ,
[        16        ,        "S"        ,        3        ,        6        ,        "p"        ,        "Sulfur"             ,       1.010,   2.0       ,    '#FFC832'  , 6 , 32.07 ]  ,
[        17        ,        "Cl"       ,        3        ,        7        ,        "p"        ,        "Chlorine"           ,       0.995,   1.948     ,    '#00FF00'  , 7 , 35.45 ]  ,
[        18        ,        "Ar"       ,        3        ,        0        ,        "p"        ,        "Argon"              ,       0.840,   1.880     ,    '#FF1493'  , 8 , 39.95 ]  ,
[        19        ,        "K"        ,        4        ,        1        ,        "s"        ,        "Potassium"          ,       2.080,   3.02      ,    '#FF1493'  , 1 , 39.10 ]  ,
[        20        ,        "Ca"       ,        4        ,        2        ,        "s"        ,        "Calcium"            ,       1.770,   2.78      ,    '#808090'  , 2 , 40.08 ]  ,
[        21        ,        "Sc"       ,        4        ,        3        ,        "d"        ,        "Scandium"           ,       1.520,   2.62      ,    '#FF1493'  , 3 , 44.96 ]  ,
[        22        ,        "Ti"       ,        4        ,        4        ,        "d"        ,        "Titanium"           ,       1.380,   2.44      ,    '#808090'  , 4 , 47.88 ]  ,
[        23        ,        "V"        ,        4        ,        5        ,        "d"        ,        "Vanadium"           ,       1.300,   2.27      ,    '#FF1493'  , 5 , 50.94 ]  ,
[        24        ,        "Cr"       ,        4        ,        6        ,        "d"        ,        "Chromium"           ,       1.335,   2.23      ,    '#808090'  , 6 , 52.00 ]  ,
[        25        ,        "Mn"       ,        4        ,        7        ,        "d"        ,        "Manganese"          ,       1.395,   2.25      ,    '#808090'  , 7 , 54.94 ]  ,
[        26        ,        "Fe"       ,        4        ,        8        ,        "d"        ,        "Iron"               ,       1.325,   2.27      ,    '#FFA500'  , 8 , 55.85 ]  ,
[        27        ,        "Co"       ,        4        ,        9        ,        "d"        ,        "Cobalt"             ,       1.305,   2.25      ,    '#FF1493'  , 9 , 58.93 ]  ,
[        28        ,        "Ni"       ,        4        ,        10       ,        "d"        ,        "Nickel"             ,       1.280,   2.23      ,    '#A52A2A'  , 0 , 63.55 ]  ,
[        29        ,        "Cu"       ,        4        ,        1        ,        "d"        ,        "Copper"             ,       1.365,   2.23      ,    '#A52A2A'  , 0 , 63.55 ]  ,
[        30        ,        "Zn"       ,        4        ,        2        ,        "d"        ,        "Zinc"               ,       1.330,   2.24      ,    '#A52A2A'  , 0 , 65.41 ]  ,
[        31        ,        "Ga"       ,        4        ,        3        ,        "p"        ,        "Gallium"            ,       1.280,   2.41      ,    '#FF1493'  , 0 , 69.72 ]  ,
[        32        ,        "Ge"       ,        4        ,        4        ,        "p"        ,        "Germanium"          ,       1.235,   2.32      ,    '#FF1493'  , 0 , 72.61 ]  ,
[        33        ,        "As"       ,        4        ,        5        ,        "p"        ,        "Arsenic"            ,       1.170,   2.25      ,    '#FF1493'  , 0 , 74.92 ]  ,
[        34        ,        "Se"       ,        4        ,        6        ,        "p"        ,        "Selenium"           ,       1.155,   2.18      ,    '#FF1493'  , 0 , 78.96 ]  ,
[        35        ,        "Br"       ,        4        ,        7        ,        "p"        ,        "Bromine"            ,       1.145,   2.22      ,    '#A52A2A'  , 0 , 79.90 ]  ,
[        36        ,        "Kr"       ,        4        ,        0        ,        "p"        ,        "Krypton"            ,       1.100,   2.00      ,    '#FF1493'  , 0 , 83.80 ]  ,
[        37        ,        "Rb"       ,        5        ,        1        ,        "s"        ,        "Rubidium"           ,       2.230,   3.15      ,    '#FF1493'  , 0 , 85.47 ]  ,
[        38        ,        "Sr"       ,        5        ,        2        ,        "s"        ,        "Strontium"          ,       1.960,   2.94      ,    '#FF1493'  , 0 , 87.62 ]  ,
[        39        ,        "Y"        ,        5        ,        3        ,        "d"        ,        "Yttrium"            ,       1.710,   2.71      ,    '#FF1493'  , 0 , 88.91 ]  ,
[        40        ,        "Zr"       ,        5        ,        4        ,        "d"        ,        "Zirconium"          ,       1.515,   2.57      ,    '#FF1493'  , 0 , 91.22 ]  ,
[        41        ,        "Nb"       ,        5        ,        5        ,        "d"        ,        "Niobium"            ,       1.410,   2.46      ,    '#FF1493'  , 0 , 92.91 ]  ,
[        42        ,        "Mo"       ,        5        ,        6        ,        "d"        ,        "Molybdenum"         ,       1.450,   2.39      ,    '#FF1493'  , 0 , 95.96 ]  ,
[        43        ,        "Tc"       ,        5        ,        7        ,        "d"        ,        "Technetium"         ,       1.455,   2.37      ,    '#FF1493'  , 0 , 97.90 ]  ,
[        44        ,        "Ru"       ,        5        ,        8        ,        "d"        ,        "Ruthenium"          ,       1.280,   2.35      ,    '#FF1493'  , 0 , 101.1 ]  ,
[        45        ,        "Rh"       ,        5        ,        9        ,        "d"        ,        "Rhodium"            ,       1.350,   2.32      ,    '#FF1493'  , 0 , 102.9 ]  ,
[        46        ,        "Pd"       ,        5        ,        10       ,        "d"        ,        "Palladium"          ,       1.355,   2.35      ,    '#FF1493'  , 0 , 106.4 ]  ,
[        47        ,        "Ag"       ,        5        ,        1        ,        "d"        ,        "Silver"             ,       1.565,   2.37      ,    '#808090'  , 0 , 107.9 ]  ,
[        48        ,        "Cd"       ,        5        ,        2        ,        "d"        ,        "Cadmium"            ,       1.515,   2.37      ,    '#FF1493'  , 0 , 112.4 ]  ,
[        49        ,        "In"       ,        5        ,        3        ,        "p"        ,        "Indium"             ,       1.495,   2.53      ,    '#FF1493'  , 0 , 114.8 ]  ,
[        50        ,        "Sn"       ,        5        ,        4        ,        "p"        ,        "Tin"                ,       1.430,   2.46      ,    '#FF1493'  , 0 , 118.7 ]  ,
[        51        ,        "Sb"       ,        5        ,        5        ,        "p"        ,        "Antimony"           ,       1.415,   2.41      ,    '#FF1493'  , 0 , 121.8 ]  ,
[        52        ,        "Te"       ,        5        ,        6        ,        "p"        ,        "Tellurium"          ,       1.375,   2.36      ,    '#FF1493'  , 0 , 127.6 ]  ,
[        53        ,        "I"        ,        5        ,        7        ,        "p"        ,        "Iodine"             ,       1.365,   2.35      ,    '#A020F0'  , 0 , 126.9 ]  ,
[        54        ,        "Xe"       ,        5        ,        0        ,        "0"        ,        "Xenon"              ,       1.300,   2.181     ,    '#FF1493'  , 0 , 131.3 ]  ,
[        55        ,        "Cs"       ,        6        ,        1        ,        "s"        ,        "Caesium"            ,       2.425,   3.30      ,    '#FF1493'  , 0 , 132.9 ]  ,
[        56        ,        "Ba"       ,        6        ,        2        ,        "s"        ,        "Barium"             ,       2.065,   3.05      ,    '#FFA500'  , 0 , 137.3 ]  ,
[        57        ,        "La"       ,        6        ,        3        ,        "f"        ,        "Lanthanum"          ,       1.820,   2.81      ,    '#FF1493'  , 0 , 138.9 ]  ,
[        58        ,        "Ce"       ,        6        ,        4        ,        "f"        ,        "Cerium"             ,       1.850,   2.00      ,    '#FF1493'  , 0 , 140.1 ]  ,
[        59        ,        "Pr"       ,        6        ,        5        ,        "f"        ,        "Praseodymium"       ,       1.850,   2.00      ,    '#FF1493'  , 0 , 140.9 ]  ,
[        60        ,        "Nd"       ,        6        ,        6        ,        "f"        ,        "Neodymium"          ,       1.850,   2.00      ,    '#FF1493'  , 0 , 144.2 ]  ,
[        61        ,        "Pm"       ,        6        ,        7        ,        "f"        ,        "Promethium"         ,       1.850,   2.00      ,    '#FF1493'  , 0 , 145.0 ]  ,
[        62        ,        "Sm"       ,        6        ,        8        ,        "f"        ,        "Samarium"           ,       1.850,   2.00      ,    '#FF1493'  , 0 , 150.4 ]  ,
[        63        ,        "Eu"       ,        6        ,        9        ,        "f"        ,        "Europium"           ,       1.850,   2.00      ,    '#FF1493'  , 0 , 151.9 ]  ,
[        64        ,        "Gd"       ,        6        ,        10       ,        "f"        ,        "Gadolinium"         ,       1.800,   2.00      ,    '#FF1493'  , 0 , 157.3 ]  ,
[        65        ,        "Tb"       ,        6        ,        11       ,        "f"        ,        "Terbium"            ,       1.750,   2.00      ,    '#FF1493'  , 0 , 158.9 ]  ,
[        66        ,        "Dy"       ,        6        ,        12       ,        "f"        ,        "Dysprosium"         ,       1.750,   2.00      ,    '#FF1493'  , 0 , 162.5 ]  ,
[        67        ,        "Ho"       ,        6        ,        13       ,        "f"        ,        "Holmium"            ,       1.750,   2.00      ,    '#FF1493'  , 0 , 164.9 ]  ,
[        68        ,        "Er"       ,        6        ,        14       ,        "f"        ,        "Erbium"             ,       1.750,   2.00      ,    '#FF1493'  , 0 , 167.3 ]  ,
[        69        ,        "Tm"       ,        6        ,        1        ,        "f"        ,        "Thulium"            ,       1.750,   2.00      ,    '#FF1493'  , 0 , 168.9 ]  ,
[        70        ,        "Yb"       ,        6        ,        2        ,        "f"        ,        "Ytterbium"          ,       1.750,   2.00      ,    '#FF1493'  , 0 , 173.0 ]  ,
[        71        ,        "Lu"       ,        6        ,        3        ,        "d"        ,        "Lutetium"           ,       1.675,   2.00      ,    '#FF1493'  , 0 , 175.0 ]  ,
[        72        ,        "Hf"       ,        6        ,        4        ,        "d"        ,        "Hafnium"            ,       1.525,   2.52      ,    '#FF1493'  , 0 , 178.5 ]  ,
[        73        ,        "Ta"       ,        6        ,        5        ,        "d"        ,        "Tantalum"           ,       1.415,   2.42      ,    '#FF1493'  , 0 , 181.0 ]  ,
[        74        ,        "W"        ,        6        ,        6        ,        "d"        ,        "Tungsten"           ,       1.405,   2.36      ,    '#FF1493'  , 0 , 183.8 ]  ,
[        75        ,        "Re"       ,        6        ,        7        ,        "d"        ,        "Rhenium"            ,       1.470,   2.35      ,    '#FF1493'  , 0 , 186.2 ]  ,
[        76        ,        "Os"       ,        6        ,        8        ,        "d"        ,        "Osmium"             ,       1.290,   2.33      ,    '#FF1493'  , 0 , 190.2 ]  ,
[        77        ,        "Ir"       ,        6        ,        9        ,        "d"        ,        "Iridium"            ,       1.360,   2.34      ,    '#FF1493'  , 0 , 192.2 ]  ,
[        78        ,        "Pt"       ,        6        ,        10       ,        "d"        ,        "Platinum"           ,       1.315,   2.37      ,    '#FF1493'  , 0 , 195.1 ]  ,
[        79        ,        "Au"       ,        6        ,        1        ,        "d"        ,        "Gold"               ,       1.395,   2.41      ,    '#DAA520'  , 0 , 197.0 ]  ,
[        80        ,        "Hg"       ,        6        ,        2        ,        "d"        ,        "Mercury"            ,       1.495,   2.25      ,    '#FF1493'  , 0 , 200.6 ]  ,
[        81        ,        "Tl"       ,        6        ,        3        ,        "p"        ,        "Thallium"           ,       1.690,   2.53      ,    '#FF1493'  , 0 , 204.4 ]  ,
[        82        ,        "Pb"       ,        6        ,        4        ,        "p"        ,        "Lead"               ,       1.635,   2.53      ,    '#FF1493'  , 0 , 207.2 ]  ,
[        83        ,        "Bi"       ,        6        ,        5        ,        "p"        ,        "Bismuth"            ,       1.530,   3.52      ,    '#FF1493'  , 0 , 209.0 ]  ,
[        84        ,        "Po"       ,        6        ,        6        ,        "p"        ,        "Polonium"           ,       1.900,   2.00      ,    '#FF1493'  , 0 , 210.0 ]  ,
[        85        ,        "At"       ,        6        ,        7        ,        "p"        ,        "Astatine"           ,       2.000,   2.00      ,    '#FF1493'  , 0 , 219.9 ]  ,
[        86        ,        "Rn"       ,        6        ,        0        ,        "0"        ,        "Radon"              ,       2.000,   2.00      ,    '#FF1493'  , 0 , 222.0 ]  ,
[        87        ,        "Fr"       ,        7        ,        1        ,        "s"        ,        "Francium"           ,       2.000,   2.00      ,    '#FF1493'  , 0 , 223.0 ]  ,
[        88        ,        "Ra"       ,        7        ,        2        ,        "s"        ,        "Radium"             ,       2.000,   2.00      ,    '#FF1493'  , 0 , 226.0 ]  ,
[        89        ,        "Ac"       ,        7        ,        3        ,        "f"        ,        "Actinium"           ,       2.000,   2.00      ,    '#FF1493'  , 0 , 227.0 ]  ,
[        90        ,        "Th"       ,        7        ,        4        ,        "f"        ,        "Thorium"            ,       2.000,   2.75      ,    '#FF1493'  , 0 , 232.0 ]  ,
[        91        ,        "Pa"       ,        7        ,        5        ,        "f"        ,        "Protactinium"       ,       2.000,   2.00      ,    '#FF1493'  , 0 , 231.0 ]  ,
[        92        ,        "U"        ,        7        ,        6        ,        "f"        ,        "Uranium"            ,       2.000,   2.65      ,    '#FF1493'  , 0 , 238.0 ]  ,
[        93        ,        "Np"       ,        7        ,        7        ,        "f"        ,        "Neptunium"          ,       2.000,   2.00      ,    '#FF1493'  , 0 , 237.0 ]  ,
[        94        ,        "Pu"       ,        7        ,        8        ,        "f"        ,        "Plutonium"          ,       2.000,   2.00      ,    '#FF1493'  , 0 , 244.0 ]  ,
[        95        ,        "Am"       ,        7        ,        9        ,        "f"        ,        "Americium"          ,       2.000,   2.00      ,    '#FF1493'  , 0 , 243.0 ]  ,
[        96        ,        "Cm"       ,        7        ,        10       ,        "f"        ,        "Curium"             ,       2.000,   2.00      ,    '#FF1493'  , 0 , 247.0 ]  ,
[        97        ,        "Bk"       ,        7        ,        11       ,        "f"        ,        "Berkelium"          ,       2.000,   2.00      ,    '#FF1493'  , 0 , 247.0 ]  ,
[        98        ,        "Cf"       ,        7        ,        12       ,        "f"        ,        "Californium"        ,       2.000,   2.00      ,    '#FF1493'  , 0 , 251.0 ]  ,
[        99        ,        "Es"       ,        7        ,        13       ,        "f"        ,        "Einsteinium"        ,       2.000,   2.00      ,    '#FF1493'  , 0 , 252.0 ]  ,
[        100       ,        "Fm"       ,        7        ,        14       ,        "f"        ,        "Fermium"            ,       2.000,   2.00      ,    '#FF1493'  , 0 , 257.0 ]  ,
[        101       ,        "Md"       ,        7        ,        1        ,        "f"        ,        "Mendelevium"        ,       2.000,   2.00      ,    '#FF1493'  , 0 , 258.0 ]  ,
[        102       ,        "No"       ,        7        ,        2        ,        "f"        ,        "Nobelium"           ,       2.000,   2.00      ,    '#FF1493'  , 0 , 259.0 ]  ,
[        103       ,        "Lr"       ,        7        ,        3        ,        "d"        ,        "Lawrencium"         ,       2.000,   2.00      ,    '#FF1493'  , 0 , 262.0 ]  ,
[        104       ,        "Rf"       ,        7        ,        4        ,        "d"        ,        "Rutherfordium"      ,       2.000,   2.00      ,    '#FF1493'  , 0 , 261.0 ]  ,
[        105       ,        "Db"       ,        7        ,        5        ,        "d"        ,        "Dubnium"            ,       2.000,   2.00      ,    '#FF1493'  , 0 , 262.0 ]  ,
[        106       ,        "Sg"       ,        7        ,        6        ,        "d"        ,        "Seaborgium"         ,       2.000,   2.00      ,    '#FF1493'  , 0 , 263.0 ]  ,
[        107       ,        "Bh"       ,        7        ,        7        ,        "d"        ,        "Bohrium"            ,       2.000,   2.00      ,    '#FF1493'  , 0 , 264.0 ]  ,
[        108       ,        "Hs"       ,        7        ,        8        ,        "d"        ,        "Hassium"            ,       2.000,   2.00      ,    '#FF1493'  , 0 , 265.0 ]  ,
[        109       ,        "Mt"       ,        7        ,        9        ,        "d"        ,        "Meitnerium"         ,       2.000,   2.00      ,    '#FF1493'  , 0 , 266.0 ]  ,
[        110       ,        "Ds"       ,        7        ,        10       ,        "d"        ,        "Darmstadtium"       ,       2.000,   2.00      ,    '#FF1493'  , 0 , 267.0 ]  ,
[        111       ,        "Rg"       ,        7        ,        1        ,        "d"        ,        "Roentgenium"        ,       2.000,   2.00      ,    '#FF1493'  , 0 , 268.0 ]  ,
[        112       ,        "Uub"      ,        7        ,        2        ,        "d"        ,        "Ununbium"           ,       2.000,   2.00      ,    '#FF1493'  , 0 , 269.0 ]  ,

[        198       ,        "E"        ,        -1        ,        -1        ,     "d"        ,        "electronPair"        ,        0.5,   0.5      ,    '#00FFFF'  , 0 , 5.489e-4 ],
[        199       ,        "X"        ,        -1        ,        -1        ,     "d"        ,        "epairDummy"          ,        0.35,  0.35     ,    '#00FFFF'  , 0 , 5.489e-4 ],
[        200       ,        "e2"       ,        -1        ,        -1        ,     "d"        ,        "electronPair"        ,        0.5,   0.5      ,    '#F0F0F0'  , 0 , 5.489e-4 ],
[        201       ,        "e+"       ,        -1        ,        -1        ,     "d"        ,        "electronUp"          ,        0.5,   0.5      ,    '#F0A010'  , 0 , 5.489e-4 ],
[        202       ,        "e-"       ,        -1        ,        -1        ,     "d"        ,        "electronDown"        ,        0.5,   0.5      ,    '#10A0F0'  , 0 , 5.489e-4 ],
]

# XYZ movie dummies: PN Hbond uses He=lone-pair, Li=sigma-hole; also X/E/e2 (see tests/tMMFF/epair)
EPAIR_SYMBOLS = frozenset({"E", "e", "e2", "e+", "e-", "He", "Li", "X"})
EPAIR_COLOR_HEX = {"He": "#00FFFF", "X": "#00FFFF", "E": "#00FFFF", "e": "#F0F0F0", "e2": "#F0F0F0", "Li": "#FFB000", "e+": "#F0A010", "e-": "#10A0F0"}
EPAIR_RADIUS = 0.35

def elementDict( ELEMENTS ):
	dic = { }
	for elem in  ELEMENTS:
		dic[ elem[1] ] = elem
	return dic

ELEMENT_DICT = elementDict( ELEMENTS )

def to_element_symbol(t):
	"""Map Paolo subtypes / epair tags → XYZ symbol (C_R→C, H8→H, He/Li/X kept)."""
	t = str(t).strip()
	if not t: raise ValueError('to_element_symbol: empty type')
	if t in EPAIR_SYMBOLS: return t
	if t.startswith('E_'): return 'He'
	if len(t) >= 2 and t[0].isalpha() and t[1].islower(): return t[0].upper() + t[1]  # Cl, Br, Si…
	return t[0].upper()

def epair_rgb(sym):
	"""RGB in [0,1] for epair dummy display (overrides elemental He/Li colors)."""
	return hex_to_float_rgb(EPAIR_COLOR_HEX[sym])

def hex_to_float_rgb(hex_color):
    # Remove the '#' from the beginning of the string
    hex_color = hex_color.lstrip('#')
    # Convert the hexadecimal string to integers for R, G, B
    r = int(hex_color[0:2], 16)  # First two characters for red
    g = int(hex_color[2:4], 16)  # Next two characters for green
    b = int(hex_color[4:6], 16)  # Last two characters for blue
    # Normalize to [0.0, 1.0] by dividing by 255
    r_float = r / 255.0
    g_float = g / 255.0
    b_float = b / 255.0
    return r_float, g_float, b_float

def getColor( elem , bFloat=True):
    ret = ELEMENT_DICT[elem][8]
    if bFloat:
        return hex_to_float_rgb( ret )
    else:
        return ret