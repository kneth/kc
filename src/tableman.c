/************************************************************************** 
  Implementation of the Symbol Table Manager for kc.

  (C) Copyright 1992-1996 by 
  Kenneth Geisshirt (kneth@fatou.ruc.dk)      Keld Nielsen (kn@kin.kiku.dk)
  Dept. of Life Sciences and Chemistry       Dept. of Theoretical Chemistry 
  Roskilde University                              University of Copenhagen
  P.O. Box 260                                         Universitetsparken 5
  4000 Roskilde                                        2100 Copenhagen East
  Denmark                                                           Denmark

  Last updated: 27 March 1996 by KG
***************************************************************************/

#include "config.h"

#include <float.h>
#include <string.h>
#include <stdlib.h>
#include <math.h>
#include "array.h"
#include "tableman.h"

#define Conc0Default  0.0

/* The tables grow as needed. They are only appended to, so an index into
   a table stays valid, but a pointer into one does not survive an add to
   the same table (see array.h). */

typedef struct SpecK {
  char    name[STRING_LENGTH];
  double  value;
} SpecK;

typedef ARRAY(SpecK) SpecKArray;

typedef struct  Spec {
  char       name[STRING_LENGTH];  /* name of species */
  double     charge;          /* charge */
  double     conc0;           /* conc. at t=0 */
  SpecKArray speck;           /* constants of the species */
} Spec;

typedef struct KKonst {
   char      name[STRING_LENGTH];  /* name of constant */
   double    value;           /* value */
} KKonst;

typedef enum {spec, konst} SymtabTag;

typedef union {
  KKonst   k;
  Spec    s;
}  Data;

typedef struct SymEntry {
  SymtabTag  tag;
  Data       d;
} SymEntry;

typedef struct SpecCoeff {
  char    name[STRING_LENGTH];
  double  charge;
  double  pow_const[2]; /* index=0 <=> reactant, index=1 <=> product */
  double  coeff[2];     /* do. */
} SpecCoeff;

typedef ARRAY(SpecCoeff) SpecCoeffArray;

typedef struct ReactEntry {
  int            react_no;
  SpecCoeffArray species;
  Direc          react_tag;
  int            sel1, sel2; /* selx=1 <=> const, selx=2 <=> rate expr */
  expr_t         t1, t2;
} ReactEntry; /* reaction matrix */

typedef struct ConstrainEntry {
  char   name[STRING_LENGTH];
  double charge;
  expr_t expr;
} ConstrainEntry;

typedef struct DynEntry {
  char       name[STRING_LENGTH];
  SpecKArray konst;
} DynEntry;

typedef struct ExprEntry {
  char        name[STRING_LENGTH];
  expr_t      expr;
  double      init_value;
} ExprEntry;

typedef struct ParamEntry {
  int in_use;         /* 1=parameter, 2=concentration */
  char name[STRING_LENGTH];
  double charge;
  double init_value;  /* initial value */
  double delta;       /* increment */
  double low, high, pref; /* other parameters */
  int    direct;      /* direction for cont. */
} ParamEntry;

typedef struct PrnEntry {
  int tag;            /* 1=name, 2=concentration */
  char name[STRING_LENGTH];
  double charge;
} PrnEntry;

typedef struct StrEntry {
  char name[STRING_LENGTH];
  char value[STRING_LENGTH];
} StrEntry;

static ARRAY(SymEntry)       symtable;   /* symbol table */
static ARRAY(ReactEntry)     reacttable; /* stoichimetric matrix */
static int                   current;    /* pointer current reaction */
static ARRAY(ConstrainEntry) contable;   /* constrain table */
static ARRAY(DynEntry)       dyntable;   /* dynamical variables */
static TableErrors           error;
static int                   search_i, search_j;   /* search vars */
static ARRAY(ExprEntry)      exprtable;  /* expression table */
static ARRAY(ParamEntry)     paramtable;
static ARRAY(PrnEntry)       prntable;
static ARRAY(StrEntry)       strtable;
static int                   autonom_system; /* 0 if autonomous ODEs, 1 otherwise */

/* The tables start empty; SetupTableMan is called once, before anything
   is added to them. */
void SetupTableMan(void) {

  current=0;
  error=NoError;
  autonom_system=0;
}  /* SetupTableMan */

/* Frees the tables and the arrays nested in their entries. The expression
   trees they point to belong to the expression arena (expr_free_all). */
void TeardownTableMan(void) {

  int i;

  for (i=0; i<symtable.len; i++)
    if (symtable.items[i].tag==spec)
      array_free(symtable.items[i].d.s.speck);
  for (i=0; i<reacttable.len; i++)
    array_free(reacttable.items[i].species);
  for (i=0; i<dyntable.len; i++)
    array_free(dyntable.items[i].konst);
  array_free(symtable);
  array_free(reacttable);
  array_free(contable);
  array_free(dyntable);
  array_free(exprtable);
  array_free(paramtable);
  array_free(prntable);
  array_free(strtable);
}  /* TeardownTableMan */

TableErrors GetError(void) {

  return error;
} /* GetError */

int GetCurrentReaction(void) {

  return current;
} /* GetCurrentReaction */

int NoOfReact(void) {

  return reacttable.len;
} /* NoOfReact */

/* The species NAME with CHARGE, or NULL. */
static Spec *FindSpec(char *name, double charge) {

  int i;

  for(i=0; i<symtable.len; i++)
    if ((symtable.items[i].tag==spec) &&
        (strcmp(symtable.items[i].d.s.name, name)==0) &&
        (symtable.items[i].d.s.charge==charge))
      return &symtable.items[i].d.s;
  return NULL;
} /* FindSpec */

static void AddSpecie(char *name, double charge) {

  SymEntry *e=array_add(symtable);

  e->tag=spec;
  (void) strcpy(e->d.s.name, name);
  e->d.s.charge=charge;
  e->d.s.conc0=Conc0Default;
} /* AddSpecie */

void NewSpecie(char *name, double charge) {

  if (FindSpec(name, charge)!=NULL)
    error=SpecAlready;
  else {
    AddSpecie(name, charge);
    error=NoError;
  } /* else */
} /* NewSpecie */

/* Adds the constant NAME to KONST, the constants of a species or a
   dynamical variable, or sets NotFound if there is no such owner. */
static void NewKonst(SpecKArray *konst, char *name, double value) {

  SpecK *k;

  if (konst==NULL) {
    error=NotFound;
    return;
  } /* if */
  k=array_add(*konst);
  strcpy(k->name, name);
  k->value=value;
  error=NoError;
} /* NewKonst */

static double GetKonst(SpecKArray *konst, char *name) {

  int j;

  if (konst!=NULL)
    for(j=0; j<konst->len; j++)
      if (strcmp(konst->items[j].name, name)==0) {
        error=NoError;
        return konst->items[j].value;
      } /* if */
  error=NotFound;
  return 0.0;
} /* GetKonst */

static SpecKArray *SpecKonst(char *name, double charge) {

  Spec *s=FindSpec(name, charge);

  return (s!=NULL) ? &s->speck : NULL;
} /* SpecKonst */

static SpecKArray *DynVarKonst(char *name) {

  int i;

  for(i=0; i<dyntable.len; i++)
    if (strcmp(dyntable.items[i].name, name)==0)
      return &dyntable.items[i].konst;
  return NULL;
} /* DynVarKonst */

void NewSpecConst(char *name1, double charge, char *name2, double value) {

  NewKonst(SpecKonst(name1, charge), name2, value);
} /* NewSpecConst */

double GetSpecConst(char *name1, double charge, char *name2) {

  return GetKonst(SpecKonst(name1, charge), name2);
} /* GetSpecConst */

void NewDynVarConst(char *dynvar, char *name, double value) {

  NewKonst(DynVarKonst(dynvar), name, value);
} /* NewDynVarConst */

double GetDynVarConst(char *name1, char *name2) {

  return GetKonst(DynVarKonst(name1), name2);
} /* GetDynVarConst */

void NewConstant(char *name, double value) {

  int i;
  SymEntry *e;

  for(i=0; i<symtable.len; i++)
    if ((symtable.items[i].tag==konst) &&
        (strcmp(name, symtable.items[i].d.k.name)==0)) {
      error=KonstAlready;
      return;
    } /* if */
  e=array_add(symtable);
  e->tag=konst;
  (void) strcpy(e->d.k.name, name);
  e->d.k.value=value;
  error=NoError;
} /* NewConstant */

/* The reaction numbered REACT_NO, or NULL. */
static ReactEntry *FindReact(int react_no) {

  int i;

  for(i=0; i<reacttable.len; i++)
    if (reacttable.items[i].react_no==react_no)
      return &reacttable.items[i];
  return NULL;
} /* FindReact */

/* The species NAME with CHARGE in reaction R, or NULL. R may be NULL. */
static SpecCoeff *FindCoeff(ReactEntry *r, char *name, double charge) {

  int j;

  if (r!=NULL)
    for(j=0; j<r->species.len; j++)
      if ((strcmp(r->species.items[j].name, name)==0) &&
          (r->species.items[j].charge==charge))
        return &r->species.items[j];
  return NULL;
} /* FindCoeff */

void NewCoeff(int react_no, char *name, double charge,
	      double coeff, int side) {

  SpecCoeff *c=FindCoeff(FindReact(react_no), name, charge);
  int k=(side==1) ? 0 : 1;

  if (c!=NULL) {
    c->coeff[k]+=coeff;
    c->pow_const[k]+=coeff;
  } /* if */
} /* NewCoeff */

double SumCoeff(int react_no, int side) {

  ReactEntry *r=FindReact(react_no);
  int j, k=(side==1) ? 0 : 1;
  double res=0.0;

  if (r!=NULL)
    for(j=0; j<r->species.len; j++)
      res+=r->species.items[j].coeff[k];
  return res;
} /* SumCoeff */

void NewPowerConst(int react_no, char *name, double charge,
		   double value, int side) {

  SpecCoeff *c=FindCoeff(FindReact(react_no), name, charge);

  if (c!=NULL)
    c->pow_const[(side==1) ? 0 : 1]=value;
} /* NewPowerConst */

/* A missing tree reads as 0, like the empty node the old copying API
   left behind. */
static expr_t OrZero(expr_t t) {

  return (t!=NULL) ? t : expr_const(0.0);
} /* OrZero */

void NewRateConst(int react, int direct, expr_t value) {
 
/* For direct: -1 = >, 0 = =, 1 = < */

  int i, finished;

  i=0;
  finished=0;
  while ((i<reacttable.len) && (finished==0)) {
    if (reacttable.items[i].react_no==react) {
      switch (reacttable.items[i].react_tag) {
      case uni: 
	if (direct==-1) {
	  reacttable.items[i].t1=value;
	  reacttable.items[i].sel1=1;
	  error=NoError;
	} /* if */
	else 
	  error=WrongDirect;
	break;
      case bi: 
	if (direct==-1) {
	  reacttable.items[i].t1=value;
	  reacttable.items[i].sel1=1;
	  error=NoError;
	} /* if */
	else if (direct==1) {
          reacttable.items[i].t2=value;
	  reacttable.items[i].sel2=1;
	  error=NoError;
	} /* else-if */
	else 
	  error=WrongDirect;
	break;
      case equi: 
	if (direct==0) {
          reacttable.items[i].t1=value;
	  reacttable.items[i].sel1=1;	
	  error=NoError;
	} /* if */
	else
	  error=WrongDirect;
	break;
      } /* switch */
      finished=1;
    } /* if */
    i++;
  } /* while */
} /* NewRateConst */

void NewRateExpr(int react, int direct, expr_t value) {
 
/* For direct: -1 = >, 0 = =, 1 = < */

  int i, finished;

  i=0;
  finished=0;
  while ((i<reacttable.len) && (finished==0)) {
    if (reacttable.items[i].react_no==react) {
      switch (reacttable.items[i].react_tag) {
      case uni: 
	if (direct==-1) {
	  reacttable.items[i].t1=value;
	  reacttable.items[i].sel1=2;
	  error=NoError;
	} /* if */
	else 
	  error=WrongDirect;
	break;
      case bi: 
	if (direct==-1) {
	  reacttable.items[i].t1=value;
	  reacttable.items[i].sel1=2;
	  error=NoError;
	} /* if */
	else if (direct==1) {
	  reacttable.items[i].t2=value;
	  reacttable.items[i].sel2=2;
	  error=NoError;
	} /* else-if */
	else 
	  error=WrongDirect;
	break;
      case equi :
	error=WrongDirect;
	break;
      } /* switch */
      finished=1;
    } /* if */
    i++;
  } /* while */
} /* NewRateExpr */

void NewBeginConc(char *name, double charge, double value) {

  int i, finished;

  finished=0;
  i=0;
  while ((i<symtable.len) && (finished==0)) {
    if (symtable.items[i].tag==spec) {
      if ((strcmp(name, symtable.items[i].d.s.name)==0) && 
	  (symtable.items[i].d.s.charge==charge)) {
        finished=1;
      } /* if */
    } /* if */
    i++;
  } /* while */
  if (finished==1) {
    symtable.items[i-1].d.s.conc0=value;
    error=NoError;
  } /* if */
  else 
    error=NonSpec;
} /* NewBeginConc */


void NewReaction(int react) {

  if (FindReact(react)!=NULL)
    error=ReactAlready;
  else
    array_add(reacttable)->react_no=react;
  current=react;
} /* NewReaction */

void AddReactionKind(int react, Direc direct) {

  ReactEntry *r=FindReact(react);

  if (r==NULL)
    error=NotFound;
  else {
    r->react_tag=direct;
    error=NoError;
  } /* else */
} /* AddReactionKind */


void SpecieInReaction(int react, char *name, double charge) {

  ReactEntry *r=FindReact(react);
  SpecCoeff *c;

  if (r==NULL)
    return;
  if (FindCoeff(r, name, charge)!=NULL)
    error=SpecAlready;
  else {
    c=array_add(r->species);
    (void) strcpy(c->name, name);
    c->charge=charge;
  } /* else */
} /* SpecieInReaction */

int GetReactNo(int counter) {
 
/****
  Please note:
  No error check is done; the user is assumed to know what he is doing 
****/

 return reacttable.items[counter].react_no;
} /* GetReactNo */


void RenameSpec(char *rename, char *name, double charge) {

  int i;

/* charge = FLT_MAX => specie is radical */
 
  (void) strcpy(rename, name);
  if (charge==FLT_MAX)
    (void) strcat(rename, "_rad\0");
  else if (charge==0.0)
    /* nothing */ ;
    else {
      (void) strcat(rename, "_\0");
      if (charge>=0.0) 
       for(i=1; i<=(int)charge; i++) 
	 (void) strcat(rename, "p\0");
      else
	for(i=1; i<=-(int)charge; i++)  
	  (void) strcat(rename, "m\0");
    } /* else */
} /* RenameSpec */

int NoOfSpec(void) {

  int i, count;

  count=0;
  for(i=0;i<symtable.len;i++) {
    if (symtable.items[i].tag==spec) 
      count++;
  } /* for */
  return count;
} /* NoOfSpec */

/* The number of species that are dynamical variables: those that no
   constraint fixes. */
int NumOfDynSpec(void) {

  int i, count;

  count=0;
  for(i=0;i<symtable.len;i++) {
    if ((symtable.items[i].tag==spec) &&
        (IsSpecInConstraint(symtable.items[i].d.s.name, symtable.items[i].d.s.charge)==0))
      count++;
  } /* for */
  return count;
} /* NumOfDynSpec */

int GetFirstSpecA(int no, char *name, double *charge,
		  double *coeff, int side) {

  ReactEntry *r=FindReact(no);

  search_i=(r!=NULL) ? (int)(r-reacttable.items) : -1;
  search_j=0;
  return GetNextSpecA(name, charge, coeff, side);
} /* GetFirstSpecA */

int GetNextSpecA(char *name, double *charge, double *coeff, int side) {

  SpecCoeff *c;

  if ((search_i<0) || (search_j>=reacttable.items[search_i].species.len))
    return 0;
  c=&reacttable.items[search_i].species.items[search_j++];
  (void) strcpy(name, c->name);
  *charge=c->charge;
  *coeff=c->coeff[side];
  return 1;
} /* GetNextSpecA */

int IsSpecInReact(int react_no, char *name, double charge, double *coeff) {

  SpecCoeff *c=FindCoeff(FindReact(react_no), name, charge);

  if (c==NULL)
    return 0;
  *coeff=c->coeff[0]-c->coeff[1];
  return 1;
} /* IsSpecInReact */

double GetCoeffInReact(int react_no, char *name, double charge, int side) {

  SpecCoeff *c=FindCoeff(FindReact(react_no), name, charge);

  return (c!=NULL) ? c->coeff[(side==1) ? 0 : 1] : 0.0;
} /* GetCoeffInReact */

double GetPowConstInReact(int react_no, char *name, double charge, int side) {

  SpecCoeff *c=FindCoeff(FindReact(react_no), name, charge);

  return (c!=NULL) ? c->pow_const[side] : 0.0;
} /* GetPowConstInReact */


int GetFirstSpecB(char *name, double *charge) {

  int finished, i;

  i=0;
  finished=0;
  while ((i<symtable.len) && (finished==0)) {
    if (symtable.items[i].tag==spec) {
      finished=1;
      search_i=i;
      (void) strcpy(name, symtable.items[i].d.s.name);
      *charge=symtable.items[i].d.s.charge;
    } /* if */
    i++;
  } /* while */
  return finished;
} /* GetFirstSpecB */

int GetNextSpecB(char *name, double *charge) {

  int finished, i;

  i=search_i+1;
  finished=0;
  while ((i<symtable.len) && (finished==0)) {
    if (symtable.items[i].tag==spec) {
      finished=1;
      search_i=i;
      (void) strcpy(name, symtable.items[i].d.s.name);
      *charge=symtable.items[i].d.s.charge;
    } /* if */
    i++;
  } /* while */
  return finished;
} /* GetNextSpecB */

/* Gets the COUNT'th species, counted from 1; an empty name if there is
   none. */
void GetSpecNo(int count, char *name, double *charge) {

  int i;

  for(i=0; i<symtable.len; i++)
    if ((symtable.items[i].tag==spec) && (--count==0)) {
      (void) strcpy(name, symtable.items[i].d.s.name);
      *charge=symtable.items[i].d.s.charge;
      return;
    } /* if */
  name[0]='\0';
  *charge=0.0;
} /* GetSpecNo */


/* An unknown reaction reads as kind uni, rate 0 and rate kind 0. */
Direc GetReactKind(int react_no) {

  ReactEntry *r=FindReact(react_no);

  return (r!=NULL) ? r->react_tag : uni;
} /* GetReactKind */

/* The reaction REACT_NO if it is of kind DIRECT, or NULL. */
static ReactEntry *FindReactOfKind(int react_no, Direc direct) {

  ReactEntry *r=FindReact(react_no);

  return ((r!=NULL) && (r->react_tag==direct)) ? r : NULL;
} /* FindReactOfKind */

expr_t GetRateConst(int react_no, Direc direct, int way) {

/****
  way is only used when direct==bi,
  way==1 <=> left-to-right
  way==2 <=> right-to-left
****/

  ReactEntry *r=FindReactOfKind(react_no, direct);

  if (r==NULL)
    return OrZero(NULL);
  return OrZero(((direct==bi) && (way!=1)) ? r->t2 : r->t1);
} /* GetRateConst */

expr_t GetRateExpr(int react_no, Direc direct, int way) {

  return GetRateConst(react_no, direct, way);
} /* GetRateExpr */

int GetRateKind(int react_no, Direc direct, int way) {

/***** 2=expression, 1=constant *****/

  ReactEntry *r=FindReactOfKind(react_no, direct);

  if (r==NULL)
    return 0;
  return ((direct==bi) && (way!=1)) ? r->sel2 : r->sel1;
} /* GetRateKind */

double GetConstant(char *name) {

  int i, finished;
  double temp=0.0;

  finished=0;
  i=0;
  while ((i<symtable.len) && (finished==0)) {
    if (symtable.items[i].tag==konst) { 
      if (strcmp(symtable.items[i].d.k.name, name)==0) {
	finished=1;
	error=NoError;
	temp=symtable.items[i].d.k.value;
      } /* if */
    } /* if */
    i++;
  } /* while */
  if (finished==0)
    error=NotFound;
  return temp;
} /* GetConstant */
      
double GetBeginConc(char *name, double charge) {

  int i, finished;
  double temp=0.0;

  finished=0;
  i=0;
  while ((i<symtable.len) && (finished==0)) {
    if (symtable.items[i].tag==spec) { 
      if ((strcmp(symtable.items[i].d.s.name, name)==0) && 
	  (symtable.items[i].d.s.charge==charge)) {
	finished=1;
	error=NoError;
	temp=symtable.items[i].d.s.conc0;
      } /* if */
    } /* if */
    i++;
  } /* while */
  if (finished==0)
    error=NotFound;
  return temp;
} /* GetBeginConc */

int GetSpecNumber(char *name, double charge) {

  int counter;
  int finished;
  int i;

  counter=0;
  finished=0;
  i=0;
  while ((finished==0) && (i<symtable.len)) {
    if (symtable.items[i].tag==spec) {
      counter++;
      if ((strcmp(symtable.items[i].d.s.name, name)==0) && 
	  (symtable.items[i].d.s.charge==charge))
	finished=1;
    } /* if  */
    i++;
  } /* while */
  return counter;
} /* GetSpecNumber */

void NewDynVar(char *name) {

  strcpy(array_add(dyntable)->name, name);
  error=NoError;
} /* NewDynVar */

int NumOfDynVar(void) {

  return dyntable.len;
} /* NumOfDynVar */

void GetDynVarNo(int i, char *name) {

  if ((i-1)>=dyntable.len) 
    error=NotFound;
  else {
    strcpy(name, dyntable.items[i-1].name);
    error=NoError;
  } /* else */
} /* GetDynVarNo */

void NewExpr(char *name, expr_t t) {

  ExprEntry *e;

  if (IsVarParameter(name)) {
    error=ExprAlready;
    return;
  } /* if */
  e=array_add(exprtable);
  strcpy(e->name, name);
  e->expr=t;
  error=NoError;
} /* NewExpr */
    
int NumOfExpr(void) {

  return exprtable.len;
} /* NumOfExpr */

expr_t GetExprNo(int no, char *name) {

  if (no>exprtable.len) {
    error=NotFound;
    return OrZero(NULL);
  } /* if */
  error=NoError;
  strcpy(name, exprtable.items[no-1].name);
  return exprtable.items[no-1].expr;
} /* GetExprNo */

int IsVarParameter(char *name) {

/****
  1 : Variable is parameter
  0 : otherwise
****/

  int i;

  for(i=0; i<exprtable.len; i++)
    if (strcmp(name, exprtable.items[i].name)==0)
      return 1;
  return 0;
} /* IsVarParameter */

void NewConstraint(char *name, double charge, expr_t t) {

  ConstrainEntry *c=array_add(contable);

  c->expr=t;
  strcpy(c->name, name);
  c->charge=charge;
  error=NoError;
} /* NewConstaint */

int NumOfConstraint(void) {

  return contable.len;
} /* NumOfConstraint */

expr_t GetConstraintNo(int no, char *name, double *charge) {

  if (no>contable.len) { 
    error=NotFound;
    return OrZero(NULL);
  } /* if */
  strcpy(name, contable.items[no-1].name);
  *charge=contable.items[no-1].charge;
  error=NoError;
  return contable.items[no-1].expr;
} /* GetConstraintNo */
   
int IsSpecInConstraint(char *name, double charge) {

/****
   return value : 0  - not found
                  >0 - constraint number
****/

  int i, finished, found;

  found=0;
  finished=0;
  i=0;

  while ((i<contable.len) && (finished==0)) {
    if ((strcmp(name, contable.items[i].name)==0) && (charge==contable.items[i].charge)) {
      finished=1;
      found=1;
    } /* if */
    i++;
  } /* while */
  if (found==1) 
    return i;
  else
    return 0;
} /* IsSpecInConstraint */

void NewParameter(char *name, double init) {

  int i;
  ParamEntry *p;

  for(i=0; i<paramtable.len; i++)
    if ((paramtable.items[i].in_use==1) &&
        (strcmp(paramtable.items[i].name, name)==0)) {
      error=ParamAlready;
      return;
    } /* if */
  p=array_add(paramtable);
  strcpy(p->name, name);
  p->init_value=init;
  p->in_use=1;
  error=NoError;
} /* NewParameter */

void NewDeltaParam(char *name, double delta) {

  int i, finished;

  finished=0;
  i=0;
  while ((i<paramtable.len) && (finished==0)) {
    if (paramtable.items[i].in_use==1) {
      if (strcmp(paramtable.items[i].name, name)==0) { 
	paramtable.items[i].delta=delta;
	finished=1;
      }
    } /* if */
    i++;
  } /* while */
} /* NewDeltaParam */

void NewDeltaConc(char *name, double charge, double delta) {

  int i, finished;
  
  finished=0;
  i=0;
  while ((i<paramtable.len) && (finished==0)) {
    if (paramtable.items[i].in_use==2) {
      if ((strcmp(paramtable.items[i].name, name)==0) && 
	  (paramtable.items[i].charge==charge)) {
	paramtable.items[i].delta=delta;
	finished=1;
      } /* if */
    } /* if */
    i++;
  } /* while */
} /* NewDeltaConc */

/* Unlike NewParameter, a duplicate is added again, as kc always did. */
void NewParamConc(char *name, double charge, double init) {

  ParamEntry *p=array_add(paramtable);

  strcpy(p->name, name);
  p->charge=charge;
  p->init_value=init;
  p->in_use=2;
  if (FindSpec(name, charge)==NULL)
    AddSpecie(name, charge);
  error=NoError;
} /* NewParamConc */

int NumOfParameter(void) {

  error=NoError;  
  return (paramtable.len);
} /* NumOfParameter */

void GetParamNo(int no, char *name, double *charge, int *form) {

  if (no>paramtable.len) 
    error=NotFound;
  else {
    strcpy(name, paramtable.items[no-1].name);
    *charge=paramtable.items[no-1].charge;
    *form=paramtable.items[no-1].in_use;
    error=NoError;
  } /* else */
} /* GetParamNo */  

int NumOfConstants(void) {

  int i, no;
  
  no=0;
  for(i=0; i<symtable.len; i++)
    if (symtable.items[i].tag==konst)
      no++;
  error=NoError;
  return no;
} /* NumOfConstants */

void GetConstantNo(int no, char *name) {

  int i;

  i=0;
  while ((i<symtable.len) && (no>0)) { 
    if (symtable.items[i].tag==konst) 
      no--;
    i++;
  } /* while */
  if (no==0) {
    strcpy(name, symtable.items[i-1].d.k.name);
    error=NoError;
  } /* if */
  else
    error=NotFound;
} /* GetConstantNo */

static void AddPrint(int tag, char *name, double charge) {

  PrnEntry *p=array_add(prntable);

  p->tag=tag;
  strcpy(p->name, name);
  p->charge=charge;
  error=NoError;
} /* AddPrint */

void NewPrintVar(char *name) {

  AddPrint(1, name, 0.0);
} /* NewPrintVar */

void NewPrintConc(char *name, double charge) {

  AddPrint(2, name, charge);
} /* NewPrintConc */

int NumOfPrint(void) {
 
  error=NoError;
  return prntable.len;
} /* NumOfPrint */

void GetPrintNo(int no, char *name, double *charge, int *tag) {

  if (no>=prntable.len)
    error=NotFound;
  else {
    *tag=prntable.items[no-1].tag;
    strcpy(name, prntable.items[no-1].name);
    *charge=prntable.items[no-1].charge;            /* may give unusable values */
    error=NoError;
  } /* else */
} /* GetPrintNo */

int IsSpecInPrnList(char *name, double charge, int tag) {

  /* return 0 is species or dyn. var. should printed */

  int i;

  i=0;
  while (i<prntable.len) {
    if (prntable.items[i].tag==tag) {
      if (tag==1) {             /* dyn var */
	if (strcmp(prntable.items[i].name, name)==0)
	  return 0;
      } else {         /* tag == 2 i.e. species */
	if ((strcmp(prntable.items[i].name, name)==0) && 
	    (prntable.items[i].charge==charge))
	  return 0;
      } /* else */
    } /* if */
    i++;
  } /* while */
  return 1;
} /* IsSpecInPrnList */
	    
int IsSpecParam(char *name, double charge) {

  int i, finished;

  finished=0;
  i=0;
  while ((i<paramtable.len) && (finished==0)) {
    if (paramtable.items[i].in_use==2) 
      if ((strcmp(paramtable.items[i].name, name)==0) && 
	  (paramtable.items[i].charge==charge))
	finished=1;
    i++;
  } /* while */
  return finished;
} /* IsSpecParam */

void NewLowHighPrefParam(char *name, double low, double high, double pref) {

  int i, finished;

  finished=0;
  i=0;
  while ((i<paramtable.len) && (finished==0)) {
    if (paramtable.items[i].in_use==1) {
      if (strcmp(name, paramtable.items[i].name)==0) {
	paramtable.items[i].low=low;
	paramtable.items[i].high=high;
	paramtable.items[i].pref=pref;
	finished=1;
	error=NoError;
      } /* if */
    } /* if */
    i++;
  } /* while */
  if (finished==0)
    error=NotFound;
} /* NewLowHighPrefParam */

void NewLowHighPrefConc(char *name, double charge, double low, 
			double high, double pref) {

  int i, finished;

  finished=0;
  i=0;
  while ((i<paramtable.len) && (finished==0)) {
    if (paramtable.items[i].in_use==2) {
      if ((strcmp(name, paramtable.items[i].name)==0) && 
	  (charge==paramtable.items[i].charge)) {
        paramtable.items[i].low=low;
        paramtable.items[i].high=high;
        paramtable.items[i].pref=pref;
        finished=1;
        error=NoError;
      } /* if */
    } /* if */
    i++;
  } /* while */
  if (finished==0)
    error=NotFound;
} /* NewLowHighPrefConc */

void GetLowHighPrefParam(char *name, double *low, double *high, 
			 double *pref) {

  int i, finished;

  finished=0;
  i=0;
  while ((i<paramtable.len) && (finished==0)) {
    if (paramtable.items[i].in_use==1) {
      if (strcmp(name, paramtable.items[i].name)==0) {
	*low=paramtable.items[i].low;
	*high=paramtable.items[i].high;
	*pref=paramtable.items[i].pref;
	finished=1;
	error=NoError;
      } /* if */
    }
    i++;
  } /* while */
  if (finished==0)
    error=NotFound;
} /* GetLowHighPrefParam */

void GetLowHighPrefConc(char *name, double charge, double *low, 
			double *high, double *pref) {

  int i, finished;

  finished=0;
  i=0;
  while ((i<paramtable.len) && (finished==0)) {
    if (paramtable.items[i].in_use==2) {
      if ((strcmp(name, paramtable.items[i].name)==0) && 
	  (charge==paramtable.items[i].charge)) {
        *low=paramtable.items[i].low;
        *high=paramtable.items[i].high;
        *pref=paramtable.items[i].pref;
        finished=1;
        error=NoError;
      } /* if */
    } /* if */
    i++;
  } /* while */
  if (finished==0)
    error=NotFound;
} /* GetLowHighConc */
    
void GetInitParam(char *name, double *val) {

  int i, finished;

  finished=0;
  i=0;
  while ((i<paramtable.len) && (finished==0)) {
    if (paramtable.items[i].in_use==1) {
      if (strcmp(name, paramtable.items[i].name)==0) {
	*val=paramtable.items[i].init_value;
	finished=1;
	error=NoError;
      } /* if */
    } /* if */
    i++;
  } /* while */
  if (finished==0)
    error=NotFound;
} /* GetInitParam */

void GetInitConc(char *name, double charge, double *val) {

  int i, finished;

  finished=0;
  i=0;
  while ((i<paramtable.len) && (finished==0)) {
    if (paramtable.items[i].in_use==2) {
      if ((strcmp(name, paramtable.items[i].name)==0) && 
	  (charge==paramtable.items[i].charge)) {
	*val=paramtable.items[i].init_value;
	finished=1;
	error=NoError;
      } /* if */
    } /* if */
    i++;
  } /* while */
  if (finished==0)
    error=NotFound;
} /* GetInitConc */

void GetDeltaParam(char *name, double *val) {

  int i, finished;

  finished=0;
  i=0;
  while ((i<paramtable.len) && (finished==0)) {
    if (paramtable.items[i].in_use==1) {
      if (strcmp(name, paramtable.items[i].name)==0) {
	*val=paramtable.items[i].delta;
	finished=1;
	error=NoError;
      } /* if */
    } /* if */
    i++;
  } /* while */
  if (finished==0)
    error=NotFound;
} /* GetDeltaParam */

void GetDeltaConc(char *name, double charge, double *val) {

  int i, finished;

  finished=0;
  i=0;
  while ((i<paramtable.len) && (finished==0)) {
    if (paramtable.items[i].in_use==2) {
      if ((strcmp(name, paramtable.items[i].name)==0) && 
	  (charge==paramtable.items[i].charge)) {
        *val=paramtable.items[i].delta;
        finished=1;
        error=NoError;
      } /* if */
    } /* if */
    i++;
  } /* while */
  if (finished==0)
    error=NotFound;
} /* GetDeltaParam */

void NewDirectForParam(char *name, int val) {

  int i, finished;
  
  finished=0;
  i=0;
  error=NotFound;
  while ((i<paramtable.len) && (finished==0)) {
    if (paramtable.items[i].in_use==1) {
      if (strcmp(name, paramtable.items[i].name)==0) {
	paramtable.items[i].direct=val;
	finished=1;
	error=NoError;
      } /* if name==paramtable.name */
    } /* if in use */
    i++;
  } /* while */
} /* NewDirectForParam */

int GetDirectForParam(char *name) {

  int i, finished;

  finished=0;
  i=0;
  while ((i<paramtable.len) && (finished==0)) {
    if (paramtable.items[i].in_use==1) {
      if (strcmp(name, paramtable.items[i].name)==0) {
	error=NoError;
	finished=1;
	return paramtable.items[i].direct;
      } /* if name == param.name */
    } /* if in use */
    i++;
  } /* while */
  error=NotFound;
  return 0;
} /* GetDirectForParam */

void NewDirectForConc(char *name, double charge, int val) {

  int i, finished;

  finished=0;
  i=0;
  error=NotFound;
  while ((i<paramtable.len) && (finished==0)) {
    if (paramtable.items[i].in_use==2) {
      if ((strcmp(name, paramtable.items[i].name)==0) && 
	  (charge==paramtable.items[i].charge)) {
	finished=1;
	paramtable.items[i].direct=val;
	error=NoError;
      } /* if name == param.name */
    } /* if in use */
    i++;
  } /* while */
} /* NewDirectForConc */

int GetDirectForConc(char *name, double charge) {
  
  int i, finished;

  finished=0;
  i=0;
  error=NotFound;
  while ((i<paramtable.len) && (finished==0)) {
    if (paramtable.items[i].in_use==2) {
      if ((strcmp(name, paramtable.items[i].name)==0) && 
	  (charge==paramtable.items[i].charge)) {
	finished=1;
	error=NoError;
	return paramtable.items[i].direct;
      }
    }
    i++;
  }
  return 0;
} /* GetDirectForConc */

void NewInitValue(char *name, double val) {

  int i, found;

  i=0;
  found=0;
  while ((i<exprtable.len) && (found==0)) {
    if (strcmp(exprtable.items[i].name, name)==0) {
      error=ExprAlready;
      found=1;
    } /* if */
    else
      i++;
  } /* while */
  if (found==1) {
    exprtable.items[i].init_value=val;
    error=NoError;
  } /* if */
  else 
    error=NotFound;
} /* NewInitValue */

double GetInitValue(char *name) {

  int i, found;
  double temp=0.0;

  error=NotFound;
  i=0;
  found=0;
  while ((i<exprtable.len) && (found==0)) {
    if (strcmp(exprtable.items[i].name, name)==0) {
      temp=exprtable.items[i].init_value;
      found=1;
      error=NoError;
    } /* if */
    else
      i++;
  } /* while */
  return temp;
} /* GetInitValue */

int NoSpecInReacs(char *name, double charge) {

  int i, res=0;

  for(i=0; i<reacttable.len; i++)
    if (FindCoeff(&reacttable.items[i], name, charge)!=NULL)
      res++;
  return res;
} /* NoSpecInReacs */

void NewStrConst(char *name, char *value) {

  StrEntry *s=array_add(strtable);

  strcpy(s->name, name);
  strcpy(s->value, value);
  error=NoError;
} /* NewStrConst */

void GetStrConst(char *name, char *value) {

  int i, finished;

  i=0;
  finished=0;
  while ((i<strtable.len) && (finished==0)) {
    if (strcmp(name, strtable.items[i].name)==0) {
      finished=1;
      error=NoError;
      strcpy(value, strtable.items[i].value);
    }
    i++;
  }
  if (finished==0)
    error=NotFound;
} /* GetStrConst */ 

int NumOfStrConst(void) {

  return strtable.len;
} /* NumOfStrConst */

void GetStrConstNo(int no, char *name, char *value) {

  if (no>strtable.len)
    error=NotFound;
  else {
    strcpy(value, strtable.items[no-1].value);
    strcpy(name, strtable.items[no-1].name);
    error=NoError;
  }
} /* GetStrConstNo */

void NonAutoSystem(void) {

  autonom_system=1;
} /* NonAutoSystem */

int IsNonAutoSystem(void) {

  return autonom_system;
} /* IsNonAutoSystem */

void GetStocMatrix(int n, int m, double **nu) {

  int     i, j, reactno;
  double  charge, coeff;
  char    name[STRING_LENGTH];
  

  for(i=0; i<n; i++) {
    reactno=GetReactNo(i);
    for(j=0; j<m; j++) {
      GetSpecNo(i, name, &charge);
      coeff=GetCoeffInReact(reactno, name, charge, 1);
      coeff-=GetCoeffInReact(reactno, name, charge, 2);
      nu[i][j]=coeff;
    } /* for j */
  } /* for i */
} /* GetStocMatrix */
      
