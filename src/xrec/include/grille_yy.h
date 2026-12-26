#ifndef GRILLE_YY_H
#define GRILLE_YY_H

/* Affichage des champs sur grille Yin-Yang (grtyp 'U'); voir rec/main/grille_yy.c */

#include <gmp.h>

#define VUE_PLANETE   0
#define VUE_YIN_YANG  1
#define VUE_YIN       2
#define VUE_YANG      3
#define NB_VUES_YY    4

int  YYGetVue(void);
void YYSetVue(int vue);
int  YYGetContourYin(void);
void YYSetContourYin(int actif);

int  YYEstYinYang(int gdid);
int  YYEstSousGrille(int gdid);
int  YYTrouverSousGrille(char grtyp, int ni, int nj, int ig1, int ig2, int ig3, int ig4);
int  YYGrilleDeVue(int gdin);

int  YYDeuxPanneaux(void);
void YYRangeesPanneau(char grtyp, int nj, float y, int *j1, int *j2);
void YYBornerLigne(float *x1, float *y1, float *x2, float *y2);

void YYConvertirLigne(int gdid, ListePointsStruct *item, float *lats, float *lons, int npts);
void YYDessiner(int indChamp);

#endif
