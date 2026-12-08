/************************************************************************** 
  Symbol Table Manager for kc.

  (C) Copyright 1992-1996 by 
  Kenneth Geisshirt (kneth@fatou.ruc.dk)          Keld Nielsen (kn@kiku.dk)
  Dept. of Life Sciences and Chemistry       Dept. of Theoretical Chemistry 
  Roskilde University                              University of Copenhagen
  P.O. Box 260                                         Universitetsparken 5
  4000 Roskilde                                        2100 Copenhagen East
  Denmark                                                           Denmark

  See kc.tex for details.

  This file contains the definition of constants, types and functions need
  by the (symbol) Table manager.

  Last updated: 2 January 1996 by KG
***************************************************************************/

#ifndef _TABLEMAN_
#define _TABLEMAN_

#include "config.h"
#include <float.h>
#include "symbmath.h" 

#define SymSize       250
#define ExprSize       50

typedef enum {NoError, TooManyPrn, TooManyConst, TooManySpec, SpecAlready, 
		KonstAlready, NonSpec, TooManyReact, WrongDirect, ReactAlready,
		NotFound, TooManyConstrain, TooManyDynVar, TooManyExpr, 
		ExprAlready, TooManyParam, ParamAlready} TableErrors;

typedef enum {uni, bi, equi} Direc;

extern void         SetupTableMan(void);
extern TableErrors  GetError(void);
extern void         NewSpecie(char *, double);
extern void         NewConstant(char *, double);
extern void         NewRateConst(int, int, expr_t);
extern void         NewRateExpr(int, int, expr_t);
extern void         NewBeginConc(char *, double, double);
extern void         SpecieInReaction(int, char *, double);
extern void         NewReaction(int);
extern int          GetCurrentReaction(void);
extern void         AddReactionKind(int, Direc);
extern int          GetReactNo(int);
extern void         RenameSpec(char *, char *, double);
extern int          NoOfSpec(void);
extern int          NumOfDynSpec(void);
extern int          GetFirstSpecA(int, char *, double *, double *, int);
extern int          GetNextSpecA(char *, double *, double *, int);
extern int          IsSpecInReact(int, char *, double, double *);
extern int          GetFirstSpecB(char *, double *);
extern int          GetNextSpecB(char *, double *);
extern double       GetCoeffInReact(int, char *, double, int);
extern double       GetPowConstInReact(int, char *, double, int);
extern void         GetSpecNo(int, char *, double *);
extern Direc        GetReactKind(int);
extern expr_t       GetRateConst(int, Direc, int);
extern expr_t       GetRateExpr(int, Direc, int);
extern int          GetRateKind(int, Direc, int);
extern int          NoOfReact(void);
extern void         NewCoeff(int, char *, double, double, int);
extern double       SumCoeff(int, int);
extern double       GetConstant(char *);
extern double       GetBeginConc(char *, double);
extern int          GetSpecNumber(char *, double);
extern void         NewDynVar(char *);
extern int          NumOfDynVar(void);
extern void         GetDynVarNo(int, char *);
extern void         NewExpr(char *, expr_t);
extern int          NumOfExpr(void);
extern expr_t       GetExprNo(int, char *);
extern int          IsVarParameter(char *);
extern void         NewPowerConst(int, char *, double, double, int);
extern void         NewConstraint(char *, double, expr_t);
extern int          NumOfConstraint(void);
extern expr_t       GetConstraintNo(int, char *, double *);
extern int          IsSpecInConstraint(char *, double);
extern void         NewSpecConst(char *, double, char *, double);
extern double       GetSpecConst(char *, double, char *);
extern void         NewParameter(char *, double);
extern void         GetParamNo(int, char *, double *, int *);
extern int          NumOfParameter(void);
extern void         NewParamConc(char *, double, double);
extern int          IsSpecParam(char *, double);
extern void         GetConstantNo(int i, char *name);
extern int          NumOfConstants(void);
extern void         NewDeltaParam(char *, double);
extern void         NewDeltaConc(char *, double, double);
extern void         GetDeltaParam(char *, double *);
extern void         GetDeltaConc(char *, double, double *);
extern void         GetInitParam(char *, double *);
extern void         GetInitConc(char *, double, double *); 
extern void         NewPrintVar(char *);
extern void         NewPrintConc(char *, double);
extern int          NumOfPrint(void);
extern void         GetPrintNo(int, char *, double *, int *);
extern int          IsSpecInPrnList(char *, double, int);
extern void         NewLowHighPrefParam(char *, double, double, double);
extern void         GetLowHighPrefParam(char *, double *, double *, double *);
extern void         NewLowHighPrefConc(char *, double, double, double, double);
extern void         GetLowHighPrefConc(char *, double, double *, double *, 
				       double *);
extern void         NewInitValue(char *, double);
extern double       GetInitValue(char *);
extern int          NoSpecInReacs(char *, double);
extern void         NewDirectForParam(char *, int);
extern int          GetDirectForParam(char *);
extern void         NewDirectForConc(char *, double, int);
extern int          GetDirectForConc(char *, double);
extern void         NewStrConst(char *, char *);
extern void         GetStrConst(char *, char *);
extern int          NumOfStrConst(void);
extern void         GetStrConstNo(int, char *, char *);
extern void         NonAutoSystem(void);
extern int          IsNonAutoSystem(void);
extern void         NewDynVarConst(char *, char *, double);
extern double       GetDynVarConst(char *, char *);
extern void         GetStocMatrix(int, int, double **);
#endif
