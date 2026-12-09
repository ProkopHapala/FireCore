#ifndef MMFFparams_h
#define MMFFparams_h
/// @file MMFFparams.h @brief This file contains class MMFFparams, which stores parameters for the Molecular Mechanics Force-field
/// @defgroup Classical_Molecular_Mechanics  Classical_Molecular_Mechanics
/// @addtogroup Classical_Molecular_Mechanics
/// @{

/*
================================================================================
File format reference for parameter tables
================================================================================

Two ASCII data files define elements and atom types. Columns are whitespace-
separated. Lines starting with '#' are comments and ignored.

1) ElementTypes.dat (preferred/full schema)
   Columns:
   1  name       (string, e.g. H, C, O)
   2  iZ         (int, atomic number)
   3  ne         (int, number of valence electrons)
   4  nv         (int, default valence / sum of bond orders)
   5  npi        (int, maximum number of pi bonds)
   6  color      (hex, e.g. 0xFF0000)
   7  Rcov       (double, covalent radius [Ang])
   8  RvdW       (double, van der Waals radius/parameter [Ang])
   9  EvdW       (double, LJ epsilon [eV])
   10 Quff       (double, UFF effective charge [e])
   11 Uuff       (double, UFF energy scale [eV])
   12 Vuff       (double, UFF energy scale [eV])
   13 Eaff       (double, QEq electronegativity [eV])   (optional)
   14 Ehard      (double, QEq hardness [eV])            (optional)
   15 Ra         (double, QEq atomic size [Ang])        (optional)
   16 eta        (double, QEq valence exponent [a.u.])  (optional)

   Example (full):
     #name  iZ ne nv npi color    Rcov  RvdW   EvdW        Quff  Uuff Vuff   Eaff  Ehard  Ra    eta
     O      8  6  2  1   0xFF0D0D 0.658 1.7500 0.00260185 2.300  0.0867 0.00078  -8.741 13.364 0.669 0.9745

Legacy/short schema (accepted by parser as fallback):
   1  name, 2 iZ, 3 ne, 4 nv, 5 color, 6 RvdW, 7 EvdW, 8 Quff, 9 Uuff, 10 Vuff,
   [optionally QEq: Eaff, Ehard, Ra, eta]
   In this legacy form, npi and Rcov are not provided; the parser sets npi=0 and
   estimates Rcov ≈ 0.6*RvdW (heuristic) and prints a debug note if verbosity>0.

2) AtomTypes.dat
   Columns:
   1  name       (string, type label, e.g. C_3, O_3, H_OH)
   2  parent     (string, parent type name or '*')
   3  element    (string, element symbol mapped via ElementTypes, e.g. C, O)
   4  epair      (string, lone-pair type name or '*')
   5  nv         (int, valence / sum of bond orders)
   6  ne         (int, number of electron pairs)
   7  npi        (int, number of pi orbitals)
   8  sym        (int, geometry code: sp3=0, sp2=1, sp1=2, ...)
   9  Ruff       (double, UFF natural bond radius)
   10 RvdW       (double, LJ distance parameter [Ang])
   11 EvdW       (double, LJ energy parameter [eV])
   12 Qbase      (double, base partial charge [e])
   13 Hb         (double, H-bond correction)
   14 Ass        (double, angle eq. sigma-sigma)        (optional)
   15 Asp        (double, angle eq. sigma-pi)           (optional)
   16 Kss        (double, force constant sigma-sigma)   (optional)
   17 Ksp        (double, force constant sigma-pi)      (optional)
   18 Kep        (double, force constant pi-lp)         (optional)
   19 Kpp        (double, force constant lp-lp)         (optional)

   Example:
     #name  parent element epair nv ne npi sym Ruff   RvdW    EvdW        Qbase Hb   Ass    Asp    Kss  Ksp Kep Kpp
     C_3    C      C       E     4  0   0   0   0.757  1.9255  0.00455323  0.0   0.0  109.47 -19.47 6.32 1.6 1.0 0.0

Paths used in tests:
 - The test driver `tests/tFitREQ/run.sh` runs from `tests/tFitREQ/` and loads
   data from `data/ElementTypes.dat` and `data/AtomTypes.dat` unless overridden
   by the Python side. Ensure the column order matches the schemas above.
================================================================================
*/

#include  "globals.h"

#include "fastmath.h"
#include "Vec2.h"
#include "Vec3.h"
#include "quaternion.h"
#include "integerOps.h"
#include "constants.h"
#include "molecular_utils.h"
#include <string>
#include <cstring>
#include <unordered_map>

#include "Atoms.h"

/// @brief Type of bond in clssical molecular mechanics force-field
class BondType{ public:
    double  length;    // bond equilibrium distance
    double  stiffness; // bond force constant
    Vec2i   atoms;     // atoms involved in the bond
    // TBD for UFF, should this be double?
    // TBD ...but this is just to have everything in a table, actually we do not need to specify it there, 
    //     force constants and equilibrium distances can be calculated just according to the atom types...
    uint8_t order;     // bond order
    inline bool            sort (){ if(atoms.x>atoms.y){ _swap(atoms.x,atoms.y); return true; } return false;  }
    inline static uint64_t getId( uint16_t at1, uint16_t at2, uint8_t order ){ if (at1>at2){ _swap(at1,at2); } return pack64( at1, at2, order, 0 ); }
    inline uint64_t        id   (){ return getId( atoms.x, atoms.y, order ); }
};

/// @brief  Type of angle in clssical molecular mechanics force-field
class AngleType{ public:
    double angle0;    // equilibrium angle
    double stiffness; // angle force constant
    Vec3i  atoms;     // atoms involved in the angle, a-b-c  or (lever1,fulcrum,lever2)
    inline bool            sort (){ if (atoms.x>atoms.z){ _swap(atoms.x,atoms.z); return true; } return false;  }
    inline static uint64_t getId(  uint16_t a, uint16_t b, uint16_t c ){ if (a>c){ _swap(a,c); } return pack64( b,a,c, 0 );  }
    inline uint64_t        id   (){ return getId( atoms.x, atoms.y, atoms.z ); }
};

/// @brief  Type of dihedral (Torsion) angle in clssical molecular mechanics force-field
class DihedralType{ public:
    Quat4i atoms; // atoms involved in the dihedral, a-b-c-d
    int    bo;    // bond order of central atoms
    int    n;     // angle periodicity
    double k;     // dihedral force constant
    double ang0;  // dihedral equilibrium angle
    inline bool            sort (){ if (atoms.y>atoms.z){ _swap(atoms.y,atoms.z); _swap(atoms.x,atoms.w); return true; } return false; }
    inline static uint64_t getId(  uint16_t a, uint16_t b, uint16_t c, uint16_t d, int order ){ if (b>c){ _swap(b,c); _swap(a,d); } return pack64( b,c,a,d+order);  }
    inline        uint64_t id   (){ return getId(atoms.x,atoms.y,atoms.z,atoms.w,bo); }
};

/// @brief Type of elemenet (e.g. H, C, O, N, etc.)
class ElementType{ public:
    char      name[4];    // symbol
    uint8_t   iZ;         // atomic number
    uint8_t   neval;      // number of valence electrons
    uint8_t   valence;    // sum of bond orders of all bonds
    uint8_t   piMax;      // maximum number of pi bonds
    uint32_t  color;      // color
    double    Rcov;       // Covalent radius
    double    RvdW;       // LJ distance parameter
    double    EvdW;       // LJ energy parameter
    double    Quff;       // effective charge in UFF
    double    Uuff;       // 
    double    Vuff;       // 
    bool      bQEq;       // flag to see if QEq params are provided
    double    Eaff;       // electronegativity
    double    Ehard;      // chemical hardness
    double    Ra;         // atomic size
    double    eta;        // valence orbital exponent

    char* toString( char * str, bool bParams=false )const{
        str         +=sprintf( str, "%s %i %i %i %i %x", name,  iZ, neval, valence, piMax, color );
        if(bParams)   sprintf( str, "%g %g %g %g   %g %g %g %g", Rcov, RvdW, EvdW, Quff,  Eaff,Ehard,Ra,eta  );
        return str;
    }
    void print(int i, bool bParams=false )const{ 
        printf           ( "ElementType[%i,%s] %i(%i,%i,%i) %x ", i,name,  iZ, neval, valence,  piMax, color ); 
        if(bParams)printf( "REQ(%g,%g,%g,%g) QEq(%g,%g,%g,%g)", Rcov, RvdW, EvdW, Quff,  Eaff,Ehard,Ra,eta ); 
        printf( "\n"  ); 
    }
    inline uint8_t nepair(){ return (neval-valence)/2; };
};

/// @brief Type of atom defined by its bonding topology and chemical environment (e.g. C_sp2, C_sp3, O_sp2_COOH ) 
class AtomType{ public:
    char      name[8];    // symbol
    uint8_t   iZ;         // atomic number
    uint8_t   valence;    // sum of bond orders of all bonds
    uint8_t   nepair;     // number of electron pairs
    uint8_t   npi;        // number of pi orbitals
    // TBD to check about this, it can be useful for UFF...
    uint8_t   sym;        // sp3=0,sp2=1, sp1=2,  ... tetrahedral, triangle, linear, kink, square, octahedral
    uint32_t  color;      // color
    double    Ruff;       // UFF natural bond radius
    double    RvdW;       // LJ distance parameter
    double    EvdW;       // LJ energy parameter
    double    Qbase;      // atomic charge
    double    Hb;         // hydrogen bond correction
    int       parrent;    // parent type
    int       element;    // corresponding element type
    int       ePairType;  // type of lone pair owned
    bool      bMMFF;      // flag to see if MMFF params are provided
    double    Ass;        // equilibrium angle value for sigma-sigma interaction (angle bending)
    double    Asp;        // equilibrium angle value for sigma-pi interaction
    double    Kss;        // force constant for sigma-sigma interaction (angle bending)
    double    Ksp;        // force constant for sigma-pi interaction
    double    Kep;        // force constant for pi-lone pair interaction
    double    Kpp;        // force constant for lone pair-lone pair interaction
    // TBD to get rid of it?
    Vec3i     subTypes=Vec3iZero;  // sp1 sp2 sp3    // Q1 Q2 Q3 (polarized)
    char* toString( char * str, bool bParams=false )const{
        str         +=sprintf( str, "%s %i %i %i %i %i", name,  iZ,  valence, nepair,npi,sym );
        if(bParams)   sprintf( str, "%g %g %g %g   %g %g %g %g %g %g",  RvdW,EvdW,Qbase,Hb,  Ass,Asp, Kss,Ksp,Kep,Kpp );
        return str;
    }
    void print(int i, bool bParams=false )const{ 
        printf           ( "AtomType[%i,%s] %i(%i,%i,%i,%i) ", i,name,  iZ,  valence, nepair,npi,sym  ); 
        if(bParams)printf( "REQH(%g,%g,%g,%g) MMFF(%g,%g,%g,%g,%g,%g)", RvdW,EvdW,Qbase,Hb,  Ass,Asp, Kss,Ksp,Kep,Kpp ); 
        printf( "\n"  ); 
    }

    Quat4d assignREQH()const{ return Quat4d{ RvdW, sqrt(EvdW), Qbase, Hb }; }
};



// TBD should we have an improper class as well...?

// ======================
// ====   MMFFparams
// ======================
static const int z2typ0[]{ 
    0, //0
    1, //H
    -1, //He
    -1, //Li
    -1, //Be
    -1, //B
    2, //C
    3, //N
    4, //O
    5  //F 
};

///  @file MMFFparams.h
///  @brief This file contains the declaration of the MMFFparams class, which stores parameters for the Molecular Mechanics Force-field
///  The MMFFparams class contains vectors and maps that store information about the different types of atoms, bonds, angles, and dihedrals. 
///  It also contains default values for bond length and stiffness, as well as a default non-bonding parameters for hydrogen-like atoms.
///  The class provides methods for initializing and printing the atom and element type dictionaries, as well as methods for retrieving the atom and element types of a given string. 
///  It also provides methods for retrieving the root parent of an atom type and converting a string to an atom type.
class MMFFparams{ public:

    // http://www.science.uwaterloo.ca/~cchieh/cact/c120/bondel.html
    
    std::vector       <ElementType>        etypes;
    std::vector       <AtomType>           atypes;
    std::vector       <std::string    >    atomTypeNames;
    std::unordered_map<std::string,int>    elementTypeDict;
    std::unordered_map<std::string,int>    atomTypeDict;

    std::vector<BondType>                      bonds;
    std::unordered_map<uint64_t,BondType*>     bonds_;
    std::unordered_map<std::string,int>        bondDict;

    std::vector<AngleType>                     angles;
    std::unordered_map<uint64_t,AngleType*>    angles_;
    std::unordered_map<std::string,int>        angleDict;

    std::vector<DihedralType>                  dihedrals;
    std::unordered_map<uint64_t,DihedralType*> dihedrals_;
    std::unordered_map<std::string,int>        dihedralDict;


    double default_bond_length      = 2.0;
    double default_bond_stiffness   = 10.0;
    //Quat4d  default_REQ           = {1.487, 0.0006808, 0.0, 0.};  // Hydrogen (RvdW, EvdW, Q, Hb)
    Quat4d  default_REQ             = {1.500, 0.0005000, 0.0, 0.};  // Hydrogen (RvdW, EvdW, Q, Hb)

    bool echoTry        =true;
    bool reportIfMissing=true;
    //bool exitIfMissing  =true;
    bool exitIfMissing  =false;

    // ==================================================================================
    //    LOAD TABLES WITH ELEMENT, ATOM, BOND, ANGLE AND DIHEDRAL TYPE SPECIFICATIONS 
    // ==================================================================================

    // extract variables from one line of the ElementTypes file
    void string2ElementType(const char * str, ElementType& etyp ){
        //char      name[4];    // symbol
        //uint8_t   iZ;         // atomic number
        //uint8_t   neval;      // number of valence electrons
        //uint8_t   valence;    // sum of bond orders of all bonds
        //uint32_t  color;      // color
        //double    RvdW;       // LJ radius
        //double    EvdW;       // LJ energy well 
        //double    Quff;       // effective charge in UFF
        //bool   bQEq;          // flag to see if QEq params are provided
        //double Eaff;          // electronegativity
        //double Ehard;         // chemical hardness
        //double Ra;            // atomic size
        //double eta;           // valence orbital exponent
        //                       1          2         3            4              5               6           7           8           9           10           11        12             13        14          15         16
        int nret = sscanf( str, "%s         %i        %i           %i             %i              %x         %lf          %lf         %lf         %lf         %lf         %lf         %lf         %lf          %lf       %lf", 
                                 etyp.name, &etyp.iZ, &etyp.neval, &etyp.valence, &etyp.piMax,  &etyp.color, &etyp.Rcov,  &etyp.RvdW, &etyp.EvdW, &etyp.Quff, &etyp.Uuff, &etyp.Vuff, &etyp.Eaff, &etyp.Ehard, &etyp.Ra, &etyp.eta );
        const int nretmin=12;
        if(nret<nretmin){
            // Fallback: legacy/short schema without npi and Rcov
            // Format: name iZ ne nv color RvdW EvdW Quff Uuff Vuff [Eaff Ehard Ra eta]
            char  name_[8]; int iZ_, ne_, nv_; unsigned int color_; double RvdW_, EvdW_, Quff_, Uuff_, Vuff_;
            double Eaff_=0, Ehard_=0, Ra_=0, eta_=0; int nret2=0;
            nret2 = sscanf( str, "%7s %i %i %i %x %lf %lf %lf %lf %lf %lf %lf %lf %lf", name_, &iZ_, &ne_, &nv_, &color_, &RvdW_, &EvdW_, &Quff_, &Uuff_, &Vuff_, &Eaff_, &Ehard_, &Ra_, &eta_ );
            if(nret2>=10){
                // assign parsed values
                strncpy(etyp.name, name_, sizeof(etyp.name)); etyp.name[sizeof(etyp.name)-1]='\0';
                etyp.iZ=iZ_; etyp.neval=ne_; etyp.valence=nv_;
                etyp.piMax=0; etyp.color=color_;
                etyp.RvdW=RvdW_; etyp.EvdW=EvdW_; etyp.Quff=Quff_; etyp.Uuff=Uuff_; etyp.Vuff=Vuff_;
                // estimate missing fields
                etyp.Rcov = 0.6*etyp.RvdW; // heuristic
                if(nret2>=14){ etyp.bQEq=true; etyp.Eaff=Eaff_; etyp.Ehard=Ehard_; etyp.Ra=Ra_; etyp.eta=eta_; }
                else         { etyp.bQEq=false; etyp.Eaff=0;    etyp.Ehard=0;     etyp.Ra=0;   etyp.eta=0;   }
                if(verbosity>0){ printf("MMFFparams::string2ElementType: legacy format parsed for '%s' (nret2=%i). Set piMax=0, Rcov≈0.6*RvdW=%.3f\n", etyp.name, nret2, etyp.Rcov ); }
                return;
            }
            // If both parsers fail, report and exit to fail fast
            printf( "ERROR in MMFFparams::string2ElementType: ElementType line is not complete or unrecognized. FullParse nret=%i, LegacyParse nret=%i. => Exit()\n", nret, nret2 );
            printf("%s\n", str );
            exit(0);
        }
        if(nret<16     ){ etyp.bQEq=false; etyp.Eaff=0; etyp.Ehard=0; etyp.Ra=0; etyp.eta=0; }else{ etyp.bQEq=true; }
    }
    
    // extract variables from one line of the AtomTypes file
    void string2AtomType(const char * str, AtomType& atyp ){
        //char      name[8];    // symbol
        //uint8_t   iZ;         // atomic number
        //uint8_t   valence;    // sum of bond orders of all bonds
        //uint8_t   nepair;     // number of electron pairs
        //uint8_t   npi;        // number of pi orbitals
        //uint8_t   sym;        // sp3=0,sp2=1, sp1=2,  ... tetrahedral, triangle, linear, kink, square, octahedral
        //uint32_t  color;      // color
        //double    Ruff;       // UFF natural bond radius
        //double    RvdW;       // LJ distance parameter
        //double    EvdW;       // LJ energy parameter
        //double    Qbase;      // atomic charge
        //double    Hb;         // hydrogen bond correction
        //int       parrent;    // parent type
        //int       element;    // corresponding element type
        //int       ePairType;  // type of lone pair owned
        //bool      bMMFF;      // flag to see if MMFF params are provided
        //double    Ass;        // equilibrium angle value for sigma-sigma interaction (angle bending)
        //double    Asp;        // equilibrium angle value for sigma-pi interaction
        //double    Kss;        // force constant for sigma-sigma interaction (angle bending)
        //double    Ksp;        // force constant for sigma-pi interaction
        //double    Kep;        // force constant for pi-lone pair interaction
        //double    Kpp;        // force constant for lone pair-lone pair interaction
        //Vec3i     subTypes=Vec3iZero;  // sp1 sp2 sp3    // Q1 Q2 Q3 (polarized)
        char parent_name[8];
        char epair_name[8];
        char element_name[4];
        //                       1          2            3             4           5              6             7          8          9           10          11          12           13        14         15         16         17         18         19
        int nret = sscanf( str, "%s         %s           %s            %s          %i             %i            %i         %i         %lf         %lf         %lf         %lf          %lf       %lf        %lf        %lf        %lf        %lf        %lf", 
                                 atyp.name, parent_name, element_name, epair_name, &atyp.valence, &atyp.nepair, &atyp.npi, &atyp.sym, &atyp.Ruff, &atyp.RvdW, &atyp.EvdW, &atyp.Qbase, &atyp.Hb, &atyp.Ass, &atyp.Asp, &atyp.Kss, &atyp.Ksp, &atyp.Kep, &atyp.Kpp );
        const int nretmin=13;
        if(nret<nretmin){ printf( "ERROR in MMFFparams::string2AtomType: AtomType(%s) is not complete (nret(%i)<nretmin(%i)) => Exit()\n", atyp.name, nret, nretmin  ); printf("%s\n", str ); exit(0); }
        if(nret<19){ atyp.bMMFF = false; atyp.Ass=0; atyp.Asp=0; atyp.Kss=0; atyp.Ksp=0; atyp.Kep=0; atyp.Kpp=0; }else{ atyp.bMMFF = true; }
        if(atypes.size()!=0){
            int iet  = getElementType(element_name, false); if(iet <0){ printf("ERROR in MMFFparams::string2AtomType: cannot find elementType (%s) of type(%s) => Exit()\n", element_name, atyp.name ); exit(0);  };
            int ipar = getAtomType   (parent_name,  false); if(ipar<0){ printf("ERROR in MMFFparams::string2AtomType: cannot find parrent type(%s) of type(%s) => Exit()\n", parent_name,  atyp.name ); exit(0); };
            int iept = getAtomType   (epair_name,   false); if(iept<0){ printf("ERROR in MMFFparams::string2AtomType: cannot find epair   type(%s) of type(%s) => Exit()\n", epair_name,   atyp.name ); exit(0); };
            const ElementType& et = etypes[iet];
            atyp.element   = iet;
            atyp.parrent   = ipar;
            atyp.ePairType = iept;
            atyp.iZ        = et.iZ;
            atyp.color     = et.color; 
        }
        atyp.subTypes=Vec3iZero;
    }

    // read and store element types
    int loadElementTypes(const char * fname, bool exitIfFail=true){
        if(verbosity>0)printf(  "MMFFparams::loadElementTypes(fname=%s)\n", fname );
        FILE * pFile = fopen(fname,"r");
        if( pFile == NULL ){
            printf("cannot find %s\n", fname );
            if(exitIfFail)exit(0);
            return -1;
        }
        char buff[1024];
        char * line;
        ElementType etyp;
        int i;
        for(i=0; ; i++){
            line = fgets( buff, 1024, pFile );
            if(line==NULL)  break;
            if(line[0]=='#')continue;
            string2ElementType( line, etyp );
            etypes.push_back(etyp);
            if( !elementTypeDict.insert({ etyp.name, etypes.size()-1} ).second ){ printf("ERROR in MMFFparams::loadElementTypes: ElementType[%i](%s) is duplicated => Exit()\n", etypes.size(), etyp.name ); printf("%s\n", line ); exit(0); };
            if(verbosity>1)printf("loadElementTypes[%i] name='%s' iZ=%i neval=%i valence=%i piMax=%i \n", etypes.size(), etyp.name, etyp.iZ, etyp.neval, etyp.valence, etyp.piMax );
        }
        fclose(pFile);
        return i;
    }

    // read and store atom types
    int loadAtomTypes(const char * fname, bool exitIfFail=true){
        if(verbosity>0)printf(  "MMFFparams::loadAtomTypes(fname=%s)\n", fname, verbosity );
        FILE * pFile = fopen(fname,"r");
        if( pFile == NULL ){
            printf("cannot find %s\n", fname );
            if(exitIfFail)exit(0);
            return -1;
        }
        char buff[1024];
        char * line;
        AtomType atyp;
        int i;
        for(i=0; ; i++){
            line = fgets( buff, 1024, pFile );
            if(line==NULL)  break;
            if(line[0]=='#')continue;
            // skip blank/whitespace-only lines (leftover atyp.name would otherwise misreport nret=-1)
            { const char* p=line; while(*p==' '||*p=='\t'||*p=='\r'||*p=='\n') p++; if(*p==0) continue; }
            string2AtomType( line, atyp );
            atypes.push_back(atyp);
            atomTypeNames.push_back( atyp.name );
            if( !atomTypeDict.insert({atyp.name, atypes.size()-1}).second ){ printf("ERROR in MMFFparams::loadAtomTypes: AtomType[%i](%s) is duplicated => Exit()\n", atypes.size(), atyp.name ); printf("%s\n", line ); exit(0); };
            if(verbosity>1)printf("loadAtomTypes[%i] name='%s' valence=%i nepair=%i npi=%i sym=%i\n", atypes.size(), atyp.name, atyp.valence, atyp.nepair, atyp.npi, atyp.sym );
        }
        fclose(pFile);
        return i;
    }

    // read and store bond types
    int loadBondTypes(const char * fname, bool exitIfFail=true, bool bWarnFlip=true){
        if(verbosity>0)printf(  "MMFFparams::loadBondTypes(fname=%s)\n", fname, verbosity );
        FILE * pFile = fopen(fname,"r");
        if( pFile == NULL ){
            printf("cannot find %s\n", fname );
            if(exitIfFail)exit(0);
            return -1;
        }
        char buff[1024];
        char names[2][8];
        char name[64];
        char * line;
        BondType bt;
        //double  length;    // bond equilibrium distance
        //double  stiffness; // bond force constant
        //Vec2i   atoms;     // atoms involved in the bond
        //uint8_t order;     // bond order
        int i;
        for( i=0; ; i++){
            line = fgets( buff, 1024, pFile );
            if(line==NULL)  break;
            if(line[0]=='#')continue;
            //                        1         2         3          4           5
            int nret = sscanf( line, "%s        %s        %i         %lf         %lf", 
                                      names[0], names[1], &bt.order, &bt.length, &bt.stiffness );
            const int nretmin=5;
            if(nret<nretmin){ printf( "ERROR in MMFFparams::loadBondTypes: BondTypes[%i](%s-%s) is not complete (nret(%i)<nretmin(%i)) => Exit()\n", bonds.size()+1, names[0], names[1], nret, nretmin  ); printf("%s\n", line ); exit(0); }
            // G.1.9: Paolo's AtomTypes.dat omits S/Si etc. while canonical BondTypes retains them — skip unknown
            // endpoint types loudly instead of aborting; molecule atoms still fail loud at lookup time.
            int it0 = getAtomType(names[0], false);
            int it1 = getAtomType(names[1], false);
            if( it0<0 || it1<0 ){
                printf("WARNING in MMFFparams::loadBondTypes: skip BondType(%s-%s) — atom type missing from loaded AtomTypes\n", names[0], names[1]);
                continue;
            }
            bt.atoms.x = it0;
            bt.atoms.y = it1;
            if( bt.sort() && bWarnFlip ){ printf("WARNING in MMFFparams::loadBondTypes: BondType[%i](%s-%s) has been flipped into (%s-%s)\n", bonds.size()+1, names[0], names[1], atypes[bt.atoms.x].name, atypes[bt.atoms.y].name ); };
            bonds.push_back( bt );
            sprintf( name, "%s-%s-%i", atypes[bt.atoms.x].name , atypes[bt.atoms.y].name, bt.order );
            if( !bondDict.insert({ name, bonds.size()-1} ).second ){ printf("ERROR in MMFFparams::loadBondTypes: BondType[%i](%s-%s) is duplicated => Exit()\n", bonds.size(), atypes[bt.atoms.x].name, atypes[bt.atoms.y].name ); printf("%s\n", line ); exit(0); };
            if(verbosity>1)printf("loadBondTypes[%i] atom1='%s' atom2='%s' order=%i\n", bonds.size(), atypes[bt.atoms.x].name, atypes[bt.atoms.y].name, bt.order );
        }
        fclose(pFile);
        return i;
    }
   
    // read and store angle types
    int loadAngleTypes(const char * fname, bool exitIfFail=true, bool bWarnFlip=true ){
       if(verbosity>0) printf(  "MMFFparams::loadAngleTypes(fname=%s)\n", fname, verbosity );
        FILE * pFile = fopen(fname,"r");
        if( pFile == NULL ){
            printf("cannot find %s\n", fname );
            if(exitIfFail)exit(0);
            return -1;
        }
        char buff[1024];
        char names[3][8];
        char name[64];
        char * line;
        AngleType ang;
        //double angle0;    // equilibrium angle
        //double stiffness; // angle force constant
        //Vec3i  atoms;     // atoms involved in the angle, a-b-c  or (lever1,fulcrum,lever2)
        int i;
        for( i=0; ; i++){
            line = fgets( buff, 1024, pFile );
            if(line==NULL)  break;
            if(line[0]=='#')continue;
            //                        1         2         3         4            5
            int nret = sscanf( line, "%s        %s        %s        %lf          %lf",     
                                      names[0], names[1], names[2], &ang.angle0, &ang.stiffness );
            const int nretmin=5;
            if(nret<nretmin){ printf( "ERROR in MMFFparams::loadAngleTypes: AngleTypes[%i](%s-%s-%s) is not complete (nret(%i)<nretmin(%i)) => Exit()\n", angles.size()+1, names[0], names[1], names[2], nret, nretmin  ); printf("%s\n", line ); exit(0); }
            int it0 = getAtomType(names[0], false);
            int it1 = getAtomType(names[1], false);
            int it2 = getAtomType(names[2], false);
            if( it0<0 || it1<0 || it2<0 ){
                printf("WARNING in MMFFparams::loadAngleTypes: skip AngleType(%s-%s-%s) — atom type missing from loaded AtomTypes\n", names[0], names[1], names[2]);
                continue;
            }
            ang.atoms.x = it0; ang.atoms.y = it1; ang.atoms.z = it2;
            if( ang.sort() && bWarnFlip ){ printf("WARNING in MMFFparams::loadAngleTypes: AngleType[%i](%s-%s-%s) has been flipped into (%s-%s-%s)\n", angles.size()+1, names[0], names[1], names[2], atypes[ang.atoms.x].name, atypes[ang.atoms.y].name, atypes[ang.atoms.z].name ); };
            sprintf( name, "%s-%s-%s", atypes[ang.atoms.x].name , atypes[ang.atoms.y].name, atypes[ang.atoms.z].name );
            angles.push_back(ang);
            if( !angleDict.insert({ name, angles.size()-1} ).second ){ printf("ERROR in MMFFparams::loadAngleTypes: AngleType[%i](%s-%s-%s)  is duplicated => Exit()\n", angles.size(), atypes[ang.atoms.x].name, atypes[ang.atoms.y].name, atypes[ang.atoms.z].name ); printf("%s\n", line ); exit(0); };
            if(verbosity>1)printf("loadAngleTypes[%i] atom1='%s' atom2='%s' atom3='%s'\n", angles.size(), atypes[ang.atoms.x].name, atypes[ang.atoms.y].name, atypes[ang.atoms.z].name );
        }
        fclose(pFile);
        return i;
    }

    // read and store dihedral angles
    int loadDihedralTypes(const char * fname, bool exitIfFail=true, bool bWarnFlip=true){
        if(verbosity>0)printf(  "MMFFparams::loadDihedralTypes(fname=%s)\n", fname, verbosity );
        FILE * pFile = fopen(fname,"r");
        if( pFile == NULL ){
            printf("cannot find %s\n", fname );
            if(exitIfFail)exit(0);
            return -1;
        }
        char buff[1024];
        char names[4][8];
        char name[64];
        char * line;
        DihedralType dih;
        //Quat4i atoms; // atoms involved in the dihedral, a-b-c-d
        //int    bo;    // bond order of central atoms
        //int    n;     // angle periodicity
        //double k;     // dihedral force constant
        //double ang0;  // dihedral equilibrium angle
        int i;
        for( i=0; ; i++){
            line = fgets( buff, 1024, pFile );
            if(line==NULL)  break;
            if(line[0]=='#')continue;
            //                        1         2         3         4         5        6       7          8
            int nret = sscanf( line, "%s        %s        %s        %s        %i       %lf     %lf        %i", 
                                      names[0], names[1], names[2], names[3], &dih.bo, &dih.k, &dih.ang0, &dih.n );
            const int nretmin=8;
            if(nret<nretmin){ printf( "ERROR in MMFFparams::loadDihedralTypes: DihedralTypes[%i](%s-%s-%s-%s) is not complete (nret(%i)<nretmin(%i)) => Exit()\n", dihedrals.size()+1, names[0], names[1], names[2], names[3], nret, nretmin  ); printf("%s\n", line ); exit(0); }
            int it0 = getAtomType(names[0], false);
            int it1 = getAtomType(names[1], false);
            int it2 = getAtomType(names[2], false);
            int it3 = getAtomType(names[3], false);
            if( it0<0 || it1<0 || it2<0 || it3<0 ){
                printf("WARNING in MMFFparams::loadDihedralTypes: skip DihedralType(%s-%s-%s-%s) — atom type missing from loaded AtomTypes\n", names[0], names[1], names[2], names[3]);
                continue;
            }
            dih.atoms.x = it0; dih.atoms.y = it1; dih.atoms.z = it2; dih.atoms.w = it3;
            if( dih.sort() && bWarnFlip ){ printf("WARNING in MMFFparams::loadDihedralTypes: DihedralType[%i](%s-%s-%s-%s) is flipped into (%s-%s-%s-%s)\n", dihedrals.size()+1, names[0], names[1], names[2], names[3], atypes[dih.atoms.x].name, atypes[dih.atoms.y].name, atypes[dih.atoms.z].name, atypes[dih.atoms.w].name ); }; 
            sprintf( name, "%s-%s-%s-%s-%i", atypes[dih.atoms.x].name , atypes[dih.atoms.y].name, atypes[dih.atoms.z].name, atypes[dih.atoms.w].name, dih.bo );
            dihedrals.push_back(dih);
            if( !dihedralDict.insert({ name, dihedrals.size()-1} ).second ){ printf("ERROR in MMFFparams::loadDihedralTypes: DihedralType[%i](%s-%s-%s-%s) is duplicated => Exit()\n", dihedrals.size(), atypes[dih.atoms.x].name, atypes[dih.atoms.y].name, atypes[dih.atoms.z].name, atypes[dih.atoms.w].name ); printf("%s\n", line ); exit(0); };
            if(verbosity>1)printf("loadDihedralTypes[%i] atom1='%s' atom2='%s' atom3='%s' atom4='%s' bond order=%i\n", dihedrals.size(), atypes[dih.atoms.x].name, atypes[dih.atoms.y].name, atypes[dih.atoms.z].name, atypes[dih.atoms.w].name, dih.bo );
        }
        fclose(pFile);
        return i;
    }

    // TBD - shall we get rid of subtypes...?
    inline void assignSubTypes( AtomType& t ){
        //printf( "assignSubTypes %s(iZ=%i)\n", t.name, t.iZ );
        char tmp_name[8];
        const char* ssub[3]{"3","2","1"};
        for(int i=0;i<3;i++){
            sprintf( tmp_name, "%s_%s", t.name, ssub[i] );  // from C generates names like C_3, C_2, C_1
            //printf( "assignSubTypes `%s`(iZ=%i)[%i] %s\n", t.name, t.iZ, i, tmp_name );
            int it = getAtomType(tmp_name, false);  // search for the subtypes in the atom type dictionary
            //printf( "assignSubTypes %s(iZ=%i)[%i] %s=%i\n", t.name, t.iZ, i, tmp_name, it );
            if(it<0)continue;
            t.subTypes.array[i] = it;
            //printf( "assignSubTypes %s(iZ=%i)[%i] %s=%i\n", t.name, t.iZ, tmp_name, it );
        }
    }

    inline void assignAllSubTypes(){
        int n=atypes.size();
        std::vector<bool> doIt(256,true); // Warrning : we assume maximum proton number 256
        for(int i=0;i<n;i++){
            AtomType& t = atypes[i];
            //printf( "assignAllSubTypes() t.iZ %i doIt.size()= %i \n", t.iZ, doIt.size() );
            //if( t.iZ>=doIt.size() ){ printf("ERROR: atype[%i] t.iZ(%i) > =doIt.size(%i) \n", i, t.iZ, doIt.size()  ); }
            if(doIt[t.iZ]){ assignSubTypes(t); doIt[t.iZ]=false; }
        }
    }

    // TBD - move dicts into load
    void makeIdDicts(){
        bonds_    .clear(); for(int i=0; i<bonds    .size(); i++){ bonds_    .insert( { bonds    [i].id(), &bonds    [i] } ); }
        angles_   .clear(); for(int i=0; i<angles   .size(); i++){ angles_   .insert( { angles   [i].id(), &angles   [i] } ); }
        dihedrals_.clear(); for(int i=0; i<dihedrals.size(); i++){ dihedrals_.insert( { dihedrals[i].id(), &dihedrals[i] } ); }
    }

    void init(const char* fElementTypes=0, const char* fAtomTypes=0, const char* fBondTypes=0, const char* fAngleTypes=0, const char* fDihedralTypes=0){
        if(fElementTypes )loadElementTypes ( fElementTypes  );
        if(fAtomTypes    ){
            loadAtomTypes( fAtomTypes );
            assignAllSubTypes();
        }
        // TBD in principle UFF does not need to read the tables below...
        if(fBondTypes    )loadBondTypes    ( fBondTypes     );
        if(fAngleTypes   )loadAngleTypes   ( fAngleTypes    );
        if(fDihedralTypes)loadDihedralTypes( fDihedralTypes );
        makeIdDicts();
    }
    // dictionaries
    void initDefaultAtomTypeDict(){
        makeDefaultAtomTypeDict( atomTypeNames, atomTypeDict );
    }

    // ====================================================================
    // ========  Select type of Element, Atom, Bond, Angle, Dihedral    ===
    // ====================================================================

    int getElementType(const char* s, bool bErr=true)const{
        //printf( "getAtomType(%s) bErr=%i \n", s, bErr );
        auto found = elementTypeDict.find(s);
        if(found==elementTypeDict.end()){ 
            if(bErr){ printf( "ERROR: MMFFparams::getElementType(%s) not found !!! => exit() \n", s ); printAtomTypeDict(); exit(0); }
            return -1; 
        }
        return found->second;  // should we rather return pointer? 
    }
    inline const ElementType*  getElementTypeObj(const char* s, bool bErr=true)const{  return &etypes[getElementType(s,bErr)]; };

    int getAtomType(const char* s, bool bErr=true)const{
        //printf( "getAtomType(%s) bErr=%i \n", s, bErr );
        auto found = atomTypeDict.find(s);
        if(found==atomTypeDict.end()){ 
            if(bErr){ printf( "ERROR: MMFFparams::getAtomType(%s) not found !!! => exit() \n", s ); printAtomTypeDict(); exit(0); }
            return -1; 
        }
        return found->second; // should we rather return pointer?
    }
    inline const AtomType* getAtomTypeObj(const char* s, bool bErr=true)const{ return &atypes[getAtomType(s,bErr)];  }


    Vec2i parseBondAtomTypes( const char* str, bool bErr=true ){
        // char sep='-',
        char name1[8];  
        char name2[8];
        sscanf( str, "%[^-]-%s", name1, name2 );
        //printf( "parseBondAtomTypes(): (%s,%s) str=%s\n", name1, name2, str );
        return Vec2i{ getAtomType(name1, bErr), getAtomType(name1, bErr) }; 
    }


    inline const ElementType* elementOfAtomType( int it )const{ return &etypes[atypes[it].element]; }

    // following the graph and getting the ancestor
    const AtomType* getRootParrent(const AtomType* t, int nrecur=0)const{
        if(nrecur>10){ printf("ERROR in MMFFparams.getRootParrent() rootParrent of type(%s) not found in %i recursions => Exit() \n", t->name, nrecur ); exit(0); }
        if( t->parrent==0 ) return t;
        if( (t->parrent<0)||(t->parrent>=atypes.size()) ){ printf("ERROR in MMFFparams.getRootParrent() type(%s).parrent==%i => Exit() \n", t->name,t->parrent ); exit(0); }
        const AtomType* par = &atypes[t->parrent];
        return getRootParrent(par,nrecur+1); // recursion
    }

    BondType* getBondType( int ityp, int jtyp, int order, bool bParrents=true, bool bElem=true )const{
        //uint64_t id = BondType::getId( atypes[atyp1].iZ, atypes[atyp2].iZ, btyp );
        uint64_t id   = BondType::getId( ityp, jtyp, order );
        auto it       = bonds_.find(id);
        if( it != bonds_.end() ){ return it->second; } 
        if(bParrents==0){
            if(reportIfMissing){ printf("WARNING getBondType(ityp=%i=%s,jtyp=%i=%s,order=%i) missing, trying find by parents(%i,%i) \n", ityp, atypes[ityp].name, jtyp,  atypes[jtyp].name, order,   atypes[ityp].parrent, atypes[jtyp].parrent ); };
            id  = BondType::getId( atypes[ityp].parrent,        jtyp,          order ); it = bonds_.find(id); if(it!=bonds_.end()){ return it->second; } 
            id  = BondType::getId(        ityp,          atypes[jtyp].parrent, order ); it = bonds_.find(id); if(it!=bonds_.end()){ return it->second; } 
            id  = BondType::getId( atypes[ityp].parrent, atypes[jtyp].parrent, order ); it = bonds_.find(id); if(it!=bonds_.end()){ return it->second; } 
        }
        if(bElem){
            if(reportIfMissing){ printf("WARNING getBondType(ityp=%i=%s,jtyp=%i=%s,order=%i) missing, trying find by elements(%i,%i) \n", ityp, atypes[ityp].name, jtyp,  atypes[jtyp].name, order, atypes[ityp].iZ, atypes[jtyp].iZ  ); };
            int i0 = atomTypeDict.find( elementOfAtomType(ityp)->name )->second;
            int j0 = atomTypeDict.find( elementOfAtomType(jtyp)->name )->second; 
            id  = BondType::getId( i0, j0, order ); 
            it = bonds_.find(id); 
            if( it!=bonds_.end()){ return it->second; }
        }
        if(reportIfMissing){ printf("WARNING getBondType(ityp=%i=%s,jtyp=%i=%s,order=%i) missing => defaults: l0 %g k %g \n", ityp, atypes[ityp].name, jtyp,  atypes[jtyp].name, order, default_bond_length, default_bond_stiffness ); };
        if(exitIfMissing){ printf("=> exit(0)\n");exit(0); };  
        return 0;
    }

    AngleType* getAngleType( int iat, int ityp, int jat, bool bWildcards=true, bool bParrents=true ){
        char tmp[64];
        if(iat>jat){ _swap(iat,jat); }

        sprintf( tmp, "%s-%s-%s", atypes[iat].name,  atypes[ityp].name,  atypes[jat].name );
        if(echoTry)printf("try angleDict[%s]\n", tmp);
        auto found = angleDict.find(tmp);
        if( found != angleDict.end() ){
            printf( "found angleDict[%s]\n", tmp );
            return &angles[found->second];
        }
        
        if(bWildcards){
            if(reportIfMissing){ printf("WARRNING getAngleType(%s-%s-%s) missing, trying find by wildcard(*-%s-*) \n", atypes[iat].name,atypes[ityp].name,atypes[jat].name,  atypes[ityp].name   ); };
            // wildcard
            sprintf( tmp, "*-%s-*", atypes[ityp].name );
            if(echoTry)printf("try angleDict[%s]\n", tmp);
            found = angleDict.find(tmp);
            if( found != angleDict.end() ){
                printf( "found angleDict[%s]\n", tmp );
                return &angles[found->second];
            }
        }

        if(bParrents){
            if(reportIfMissing){ printf("WARRNING getAngleType(%s-%s-%s) missing, trying find by parrents(%s-%s-%s) \n", atypes[iat].name,atypes[ityp].name,atypes[jat].name,   atypes[atypes[iat].parrent].name, atypes[atypes[ityp].parrent].name, atypes[atypes[jat].parrent].name ); };
            int i1,i2,i3;
            for(int i=0; i<8; i++ ){
                if(i&1){ i1=atypes[ityp].parrent; }else{ i1=ityp; }
                if(i&2){ i2=atypes[iat ].parrent; }else{ i2=iat;  }
                if(i&4){ i3=atypes[jat ].parrent; }else{ i3=jat;  }
                sprintf( tmp, "%s-%s-%s", atypes[i2].name, atypes[i1].name, atypes[i3].name );
                if(echoTry)printf("try angleDict[%s]\n", tmp);
                found = angleDict.find(tmp);
                if( found != angleDict.end() ){
                    printf( "found[%i] angleDict[%s]\n", i, tmp );
                    return &angles[found->second];
                }
            }
            if(bWildcards){
                if(reportIfMissing){ printf("WARRNING getAngleType(%s-%s-%s) missing, trying find by wildcard&parents(*-%s-*) \n", atypes[iat].name,atypes[ityp].name,atypes[jat].name,    atypes[atypes[ityp].parrent].name ); };
                int i1;
                for(int i=0; i<2; i++ ){
                    if(i&1){ i1=atypes[ityp].parrent; }else{ i1=ityp; }
                    sprintf( tmp, "*-%s-*", atypes[i1].name );
                    if(echoTry)printf("try angleDict[%s]\n", tmp);
                    found = angleDict.find(tmp);
                    if( found != angleDict.end() ){
                        printf( "found[%i] angleDict[%s]\n", i, tmp );
                        return &angles[found->second];
                    }
                }   
            }
        }

        return 0;
    }

    DihedralType* getDihedralType( int iat, int ityp, int jtyp, int jat, int order, bool bWildcards=true, bool bParrents=true ){
        char tmp[64];
        if(ityp>jtyp){ _swap(ityp,jtyp); _swap(iat,jat); }
        sprintf( tmp, "%s-%s-%s-%s-%i", atypes[iat].name,atypes[ityp].name,atypes[jtyp].name,atypes[jat].name, order );
        if(echoTry)printf("try dihedralDict[%s]\n", tmp);
        auto found = dihedralDict.find(tmp);
        if( found != dihedralDict.end() ){ 
            printf( "found dihedralDict[%s]\n", tmp );
            return &dihedrals[found->second];
        }
        if(bWildcards){
            if(reportIfMissing){ printf("WARRNING getDihedralType(%s-%s-%s-%s-%i) missing, trying find by wildcard(*-%s-%s-*-%i) \n", atypes[iat].name,atypes[ityp].name,atypes[jtyp].name,atypes[jat].name,order,  atypes[ityp].name,atypes[jtyp].name,order  ); };
            sprintf( tmp, "*-%s-%s-*-%i", atypes[ityp].name,atypes[jtyp].name,  order );
            if(echoTry)printf("try dihedralDict[%s]\n", tmp);
            found = dihedralDict.find(tmp);
            if( found != dihedralDict.end() ){ 
                printf( "found dihedralDict[%s]\n", tmp );
                return &dihedrals[found->second];
            }
        }
        if(bParrents){
            if(reportIfMissing){ printf("WARRNING getDihedralType(%s-%s-%s-%s-%i) missing, trying find by parrents(*-%s-%s-*-%i) \n", atypes[iat].name,atypes[ityp].name,atypes[jtyp].name,atypes[jat].name,order,  atypes[ityp].name,atypes[jtyp].name,order   ); };
            int i1,i2,i3,i4;
            for(int i=0; i<16; i++ ){
                if(i&1){ i1=atypes[iat ].parrent; }else{ i1=iat;  }
                if(i&4){ i2=atypes[ityp].parrent; }else{ i2=ityp; }
                if(i&8){ i3=atypes[jtyp].parrent; }else{ i3=jtyp; }
                if(i&2){ i4=atypes[jat ].parrent; }else{ i4=jat;  }
                if(i2>i3){ _swap(i2,i3); _swap(i1,i4); }
                sprintf( tmp, "%s-%s-%s-%s-%i", atypes[i1].name,atypes[i2].name,atypes[i3].name,atypes[i4].name,  order );
                if(echoTry)printf("try dihedralDict[%s]\n", tmp);
                found = dihedralDict.find(tmp);
                if( found != dihedralDict.end() ){ 
                    printf( "found dihedralDict[%s]\n", tmp );
                    return &dihedrals[found->second];
                }
            }
            if(bWildcards){
                if(reportIfMissing){ printf("WARRNING getDihedralType(%s-%s-%s-%s-%i) missing, trying find by wildcard&parrents(*-%s-%s-*-%i) \n", atypes[iat].name,atypes[ityp].name,atypes[jtyp].name,atypes[jat].name,order,  atypes[ityp].name,atypes[jtyp].name,order   ); };
                int i1,i2;
                for(int i=0; i<16; i++ ){
                    if(i&1){ i1=atypes[ityp].parrent; }else{ i1=ityp; }
                    if(i&2){ i2=atypes[jtyp].parrent; }else{ i2=jtyp; }
                    if(i1>i2){ _swap(i1,i2); }
                    sprintf( tmp, "*-%s-%s-*-%i", atypes[i1].name,atypes[i2].name,  order );
                    if(echoTry)printf("try dihedralDict[%s]\n", tmp);
                    found = dihedralDict.find(tmp);
                    if( found != dihedralDict.end() ){
                        printf( "found angleDict[%s]\n", tmp );
                        return &dihedrals[found->second];
                    }
                }   
            }
        }
        return 0;
    }
    ////////////////////////////
    // END OF TYPE ASSIGNMENT //
    ////////////////////////////

    /////////////////////////////
    // ASSIGNING FF PARAMETERS //
    /////////////////////////////
    // TBD should we do it here?
    // assigning bond parameters
    bool getBondParams( int ityp, int jtyp, int order,  double& l0, double& k, bool bParrents=true, bool bElem=true )const{
        //printf( "MMFFBuilder::getBondParams() types(%i,%i) order=%i bParrents=%i bElem=%i \n",  ityp, jtyp, order, bParrents, bElem );
        BondType* bp = getBondType( ityp, jtyp, order, bParrents, bElem );
        if( bp==0 ){ l0=default_bond_length; k=default_bond_stiffness; return false; }else{ l0=bp->length; k=bp->stiffness; return true; }
    }

    void fillBondParams( int nbonds, Vec2i * bond2atom, int * bondOrder, int * atomType, double * bond_0, double * bond_k ){
        //printf("fillBondParams: %i\n", nbonds);
        for(int i=0; i<nbonds; i++){
            Vec2i ib = bond2atom[i];
            getBondParams( atomType[ib.x], atomType[ib.y], bondOrder[i], bond_0[i], bond_k[i] );
            //printf( "%i (%i %i) %i %g %g \n", i, atomType[ib.x], atomType[ib.y], bondOrder[i], bond_0[i], bond_k[i] );
        }
    }

    // assigning angle parameters UFF
    // TBD it returns the force constant only, not the equilibrium angle...
    double assignAngleParamUFF( int ic, int ia, int ib, double ra, double rb )const{  
        const AtomType& tc    = atypes[ic];
        const ElementType* ei = elementOfAtomType(ia);
        const ElementType* ej = elementOfAtomType(ib);
        double Qi = ei->Quff;
        double Qj = ej->Quff;
        double ang0 = tc.Ass*deg2rad;
        double c0 = cos(ang0);
        double s0 = sin(ang0);
        double r = sqrt(  ra*ra + rb*rb - 2*ra*rb*c0 ); // equlibirum distance (bond lenght) between peripheral atoms
        double K =  28.79898 * Qi*Qj * ( 3. *ra*rb*s0*s0 - r*r*c0  ) /( r*r*r*r*r );
        return K;
    }

    // vector with all non-bonded parameters
    inline void assignRE( int ityp, Quat4d& REQ, bool bSqrtE=true, bool bHB=true )const{
        REQ.x    = atypes[ityp].RvdW;
        double e = atypes[ityp].EvdW;
        if(bSqrtE) e=sqrt(e); // This is correct, EvdW in tables is energy, but we often use sqrt(E) in formulas for numerical efficiency of mixing (Eij=Ei*Ej instead of Eij=sqrt(Eii*Ejj))
        REQ.y = e;
        if(bHB) REQ.w = atypes[ityp].Hb; // Hbond Correction
    }

    void assignREs( int n, int * itypes, Quat4d * REQs, bool bSqrtE=true, bool bQ0=false )const{
        printf( "MMFFparams::assignREs(%i) @itypes=%li \n", n, (long)itypes );
        for(int i=0; i<n; i++){
            const int ityp = itypes[i];
            //printf( " assignREs[%i] %i RE(%g,%g) name=%s\n", i, ityp, atypes[ityp].RvdW, atypes[ityp].EvdW, atypes[ityp].name );
            assignRE( ityp, REQs[i], bSqrtE );
            if(bQ0) REQs[i].z=0;
        }
    }

    // assign QEq parameters
    // TBD only electronegativity and hardness are considered...
    void assignQEq( int n, int* itypes, double* affins, double* hards )const{
        //printf( "MMFFparams::assignQEq(%i) @itypes=%li @affins=%li @hards=%li \n", n, itypes, affins, hards );
        for(int i=0; i<n; i++){
            int ityp = itypes[i];
            int iet  = atypes[ityp].element; 
            affins[i]=etypes[iet].Eaff;
            hards [i]=etypes[iet].Ehard;
            //printf( "assignQEq[%i](ityp=%i,iet=%i) -> (affins=%g,hards=%g)\n", i, ityp, iet, affins[i], hards[i] );
        }
    }

    // =========== PRINT STUFF 

    void printBond(int i)const{
        const BondType& t = bonds[i];
        printf( "bondType[%3i] %s-%s l0(%7.3f) k(%7.3f)\n", i, atypes[t.atoms.x].name, atypes[t.atoms.y].name, t.length, t.stiffness );
    }
    void printAngle(int i)const{
        const AngleType& t = angles[i];
        printf( "angleType[%3i] %s-%s-%s ang0(%7.3f) k(%7.3f) \n", i, atypes[t.atoms.x].name, atypes[t.atoms.y].name, atypes[t.atoms.z].name, t.angle0, t.stiffness );
    }
    void printDihedral(int i)const{
        const DihedralType& t = dihedrals[i];
        printf( "dihedralType[%3i] %s-%s-%s-%s ang0(%7.3f) k(%7.3f) n(%i)\n", i, atypes[t.atoms.x].name, atypes[t.atoms.y].name, atypes[t.atoms.z].name, atypes[t.atoms.w].name, t.ang0, t.k, t.n );
    }

    void printElementTypes (bool bParams=true) const{ printf("MMFFparams::printElementTypes()\n");  for(int i=0; i<etypes   .size(); i++ ){ etypes[i].print(i, bParams ); } }
    void printAtomTypes    (bool bParams=true) const{ printf("MMFFparams::printAtomTypes()\n");     for(int i=0; i<atypes   .size(); i++ ){ atypes[i].print(i, bParams ); } }
    void printBondTypes    ()                  const{ printf("MMFFparams::printBondTypes()\n");     for(int i=0; i<bonds    .size(); i++ ){ printBond(i);     } }
    void printAngleTypes   ()                  const{ printf("MMFFparams::printAngleTypes()\n");    for(int i=0; i<angles   .size(); i++ ){ printAngle(i);    } }
    void printDihedralTypes()                  const{ printf("MMFFparams::printDihedralTypes()\n"); for(int i=0; i<dihedrals.size(); i++ ){ printDihedral(i); } }
    void printAngleTypesDict()                 const{ printf("MMFFparams::printAngleTypesDict()\n");for( const auto& it : angleDict ){ printf("angle(%s)[%i]\n", it.first.c_str(), it.second ); } }
    void printAtomTypeDict   ()const{for(int i=0; i<atomTypeNames.size(); i++){ printf( "AtomType[%i] %s %i\n", i, atypes[i].name, atomTypeDict.find(atypes[i].name)->second );         };}
    void printElementTypeDict()const{for(int i=0; i<atomTypeNames.size(); i++){ printf( "ElementType[%i] %s %i\n", i,  etypes[i].name, elementTypeDict.find(etypes[i].name)->second );  };}


    void printTypesOfAtoms(int n, int* itypes, bool bNameOnly=true, bool bParams=true) const{
        printf("MMFFparams::printTypesOfAtoms(%i) @itypes=%li \n", n, itypes );
        for(int i=0; i<n; i++){
            int ityp = itypes[i];
            if(bNameOnly){ printf( "atom %3i t: %3i %-8s\n", i, ityp, atypes[ityp].name ); }
            else         { atypes[ityp].print(ityp, bParams); }
        }

    }

    bool cellFromString( char* s, Mat3d& lvec )const{
        char c[3]; Mat3d M;
        int n = sscanf( s, "%c%c%c %lf %lf %lf   %lf %lf %lf   %lf %lf %lf", c,c+1,c+2, &(M.a.x),&(M.a.y),&(M.a.z),   &(M.b.x),&(M.b.y),&(M.b.z),   &(M.c.x),&(M.c.y),&(M.c.z) );
        //printf( "cellFromString() n=%i %c%c%c (%g,%g,%g)(%g,%g,%g)(%g,%g,%g) \n", n, c[0],c[1],c[2], M.a.x,M.a.y,M.a.z,   M.b.x,M.b.y,M.b.z,   M.c.x,M.c.y,M.c.z );
        if( (n==12) && (c[0]=='l')&&(c[1]=='v')&&(c[2]=='s') ){
            lvec=M;
            //printf( "cellFromString() lvec (%g,%g,%g)(%g,%g,%g)(%g,%g,%g) \n",  lvec.a.x,lvec.a.y,lvec.a.z,   lvec.b.x,lvec.b.y,lvec.b.z,   lvec.c.x,lvec.c.y,lvec.c.z );
            return true;
        }
        return false;
    }

    // read an xyz file
    int loadXYZ(const char* fname, int& natoms, Vec3d** apos_, Quat4d** REQs_=0, int** atype_=0, int** npis_=0, Mat3d* lvec=0, int verbosity=0, bool** typeFixed_=0 )const{
        //printf( "MMFFparams::loadXYZ(%s) @apos_=%li @REQs_=%li @atype_=%li @npis_=%li \n", fname, (long)apos_, (long)REQs_, (long)atype_, (long)npis_ );
        FILE * pFile = fopen(fname,"r");
        if( pFile == NULL ){
            printf("cannot find %s\n", fname );
            return -1;
        }
        const int nbuf=1024;
        char buff[nbuf];
        char * line;
        // read the number of atoms
        line = fgets( buff, nbuf, pFile );
        sscanf( line, "%i", &natoms );
        Vec3d* apos  =_reallocPointer( apos_,  natoms );
        Quat4d* REQs =_reallocPointer( REQs_,  natoms );
        int*   atype =_reallocPointer( atype_, natoms );
        int*   npis  =_reallocPointer( npis_,  natoms );
        bool*  typeFixed =_reallocPointer( typeFixed_, natoms );
        // read cell vectors (if present)
        line = fgets( buff, nbuf, pFile );
        int ret=0;
        if(lvec){ if( cellFromString( buff, *lvec ) ){ ret=1; }else{ printf("WARNING: lvec not read from %s \n", fname ); } }
        char at_name[8];
        double junk; 
        int npi;
        double Q,H;
        //printf("MMFFparams::loadXYZ() natoms=%i \n", natoms ); 
        for(int i=0; i<natoms; i++){
            line = fgets( buff, nbuf, pFile );
            if(line == NULL) { printf( "ERORR in MMFFparams::loadXYZ(%s) Unexpected end of file while reading atom %i (natom=%i)\n", fname, i, natoms ); fclose(pFile); exit(0); }
            //printf("MMFFparams::fgets[%i](%s)\n", i, line ); 
            //int nret = sscanf( line, "%s %lf %lf %lf %lf \n", at_name, &apos[i].x, &apos[i].y, &apos[i].z, &Q, &npi );
            int nret = sscanf( line, "%s %lf %lf %lf %lf %lf %i", at_name, &apos[i].x, &apos[i].y, &apos[i].z, &Q, &H, &npi  );
            //printf( "MMFFparams::loadXYZ() atom[%i] %s xyz(%12.6f,%12.6f,%12.6f) Q,Hb(%12.6f,%12.6f) npi=%i\n", i, at_name, apos[i].x, apos[i].y, apos[i].z, Q, H, npi  );
            if( nret < 4 ){ printf( "ERROR in MMFFparams::loadXYZ: position of atom %i is not complete => Exit()\n", i  ); printf("%s\n", line ); fclose(pFile); exit(0); }
            if( nret < 5 ){ Q=0; };
            if( nret < 6 ){ H=0; };
            if( nret < 7 ){ npi=-1; };
            if(npis){ npis[i] =npi; };
            auto it = atomTypeDict.find( at_name );
            if( it != atomTypeDict.end() ){
                int ityp=it->second;
                if(atype_)atype[i] = ityp;
                // XYZ first-column labels are authoritative only when they are more specific than the bare element symbol.
                // Bare `C/N/O/H` inputs must still allow topology-based hybridization inference; labels like C_R/C_2/N3/H5 do not.
                if(typeFixed_){ typeFixed[i] = strcmp( at_name, elementOfAtomType(ityp)->name ) != 0; }
                if(REQs_){ assignRE( ityp, REQs[i], true ); REQs[i].z=Q; REQs[i].w=H; }
            }else{
                if(atype_)atype[i] = -1;
                if(typeFixed_)typeFixed[i] = false;
                if(REQs_)REQs[i]  = default_REQ;
            }
            //printf( "MMFFparams::loadXYZ() atom[%3i] atyp(%3i) xyz(%12.6f,%12.6f,%12.6f) REQs(%12.6f,%12.6f,%12.6f,%12.6f) \n", i, atype[i], apos[i].x, apos[i].y, apos[i].z, REQs[i].x,REQs[i].y,REQs[i].z, REQs[i].w  );
        }
        fclose(pFile);
        printf( "MMFFparams::loadXYZ() DONE \n" );
        return ret;
    }

    void writeXYZ( FILE* pfile, int n, const int* atyps, const Vec3d* apos, const char* comment="#comment", const Quat4d* REQs=0, bool just_Element=true, int npi=0, Vec3i nPBC=Vec3i{1,1,1}, Mat3d lvec=Mat3dIdentity, bool bHead=true )const{
        int npbc = nPBC.totprod();
        //printf( "MMFFparams::writeXYZ() n=%i npbc=%i REQs=%li just_Element=%i\n", n, npbc, (long)REQs, just_Element );
        if(bHead){
            fprintf(pfile, "%i\n", (n+npi)*npbc );
            // TBD print lattice vectors
            fprintf(pfile, "%s \n", comment );
        }
        //printf( "MM::Params::writeXYZ() nPBC={%i,%i,%i}\n", nPBC.x,nPBC.y,nPBC.z );
        for(int ic=0;ic<nPBC.z;ic++){ for(int ib=0;ib<nPBC.y;ib++){ for(int ia=0;ia<nPBC.x;ia++){
            Vec3d shift = lvec.a*ia + lvec.b*ib + lvec.c*ic; 
            //printf( "MM::Params::writeXYZ() iPBC(%i,%i,%i) shift(%g,%g,%g)\n", ia,ib,ic, shift.x,shift.y,shift.z );
            //// //////////////------------------- 
        for(int i=0; i<n; i++){
            //printf( "writeXYZ()[%i] \n", i );
            int ityp   = atyps[i];
            const Vec3d&  pi = apos[i] + shift;
            const char* symbol; 
            bool byName = true;
            //printf( "writeXYZ()[%i] ityp %i \n", i, ityp );
            if(just_Element){ 
                byName = false;
                symbol =  etypes[ atypes[ityp].element ].name;
            }
            //printf( "writeXYZ()[%i] ityp %i %s \n", i, ityp, symbol );
            if(byName){ symbol = atomTypeNames[ityp].c_str(); }
            //printf( "write2xyz %i %i (%g,%g,%g) %s \n", i, ityp, pi.x,pi.y,pi.z, atypes[ityp].name );
            if(REQs){ fprintf( pfile, "%s   %15.10f   %15.10f   %15.10f     %10.6f\n", symbol, pi.x,pi.y,pi.z, REQs[i].z ); }
            else    { fprintf( pfile, "%s   %15.10f   %15.10f   %15.10f \n"          , symbol, pi.x,pi.y,pi.z            ); }
        }
        }}}
        for(int i=0; i<npi; i++){
            const Vec3d&  pi = apos[i] + apos[i+n];
            fprintf( pfile, "Pi   %15.10f   %15.10f   %15.10f \n", pi.x,pi.y,pi.z            );

        }
    }
    void writeXYZ( FILE* pfile, Atoms* atoms, const char* comment="#comment", const Quat4d* REQs=0, bool just_Element=true, int npi=0, Vec3i nPBC=Vec3i{1,1,1} ){
        Mat3d lvec;
        if(atoms->lvec){ lvec=*atoms->lvec; }else{ lvec=Mat3dIdentity; }
        writeXYZ( pfile, atoms->natoms, atoms->atypes, atoms->apos, comment, REQs, just_Element, npi, nPBC, lvec );
    }

    int saveXYZ( const char * fname, int n, const int* atyps, const Vec3d* apos, const char* comment="#comment", const Quat4d* REQs=0, const char* mode="w", bool just_Element=true, Vec3i nPBC=Vec3i{1,1,1}, Mat3d lvec=Mat3dIdentity ){
        if(verbosity>1) printf( "MMFFparams::saveXYZ(%s) \n", fname );
        FILE* pfile = fopen(fname, mode );
        if( pfile == NULL ) return -1;
        writeXYZ( pfile, n, atyps, apos, comment, REQs, just_Element, 0, nPBC, lvec );
        fclose(pfile);
        return n;
    }

    void clear( bool bShring=false ){
        etypes.clear();
        atypes.clear();
        atomTypeNames.clear();
        elementTypeDict.clear();
        atomTypeDict.clear();

        bonds.clear();
        bonds_.clear();
        bondDict.clear();

        angles.clear();
        angles_.clear();
        angleDict.clear();

        dihedrals.clear();
        dihedrals_.clear();
        dihedralDict.clear();
        if(bShring){
            etypes.shrink_to_fit();
            atypes.shrink_to_fit();
            atomTypeNames.shrink_to_fit();
            elementTypeDict.rehash(0);
            atomTypeDict.rehash(0);

            bonds.shrink_to_fit();
            bonds_.rehash(0);
            bondDict.rehash(0);

            angles.shrink_to_fit();
            angles_.rehash(0);
            angleDict.rehash(0);

            dihedrals.shrink_to_fit();
            dihedrals_.rehash(0);
            dihedralDict.rehash(0);
        }
    }
    //////////////
    // END MISC //
    //////////////

};

/// @}

#endif
