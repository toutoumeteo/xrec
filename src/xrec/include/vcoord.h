#ifndef VCOORD_H
#define VCOORD_H

/*
 Calcul de la pression sur les niveaux d'un champ avec la bibliotheque vgrid.

 Ce module ne depend ni de l'affichage ni de la structure _Champ. Les pressions
 y entrent et en sortent en hPa ; la conversion en Pa pour vgrid est interne.
*/

#include <vgrid.h>

#define VC_OK                   0
#define VC_KIND_NON_SUPPORTE    1  /* Coordonnee en hauteur, theta, etc. */
#define VC_PAS_DE_DESCRIPTEUR   2  /* Ni !!, ni HY/PT utilisables */
#define VC_REF_ABSENTE          3  /* P0 absent du fichier */
#define VC_REF_LS_ABSENTE       4  /* P0LS absent (coordonnee SLEVE) */
#define VC_NIVEAU_INCONNU       5  /* ip1 absent du descripteur */
#define VC_ERREUR_LECTURE       6  /* Lecture ou allocation impossible */
#define VC_AVERT_GRILLE         7  /* Avertissement seulement : voir grilleDifferente */
#define VC_PX_ABSENT            8  /* PX absent pour au moins un niveau */

typedef struct
{
  vgrid_descriptor *vgd;
  int  vcode;
  int  grilleDifferente;      /* Le !! utilise n'est pas celui de la grille du champ */
  char ref[VGD_LEN_RFLD];     /* Champ de reference, normalement P0 */
  char refLS[VGD_LEN_RFLS];   /* Champ de grande echelle ; vide si inutilise */
} _VCoord;

/* Lit le descripteur vertical des champs de type "kind" (selon convip).
   grtyp, ig1 et ig2 sont ceux du champ : ils servent a choisir le bon !!. */
int  VCoordLire(_VCoord *vc, int iun, int kind, char grtyp, int ig1, int ig2);

/* Lit P0, et P0LS au besoin, sur la grille source (hPa). *p0 et *p0ls sont
   alloues ici et doivent etre liberes par l'appelant ; *p0ls peut etre NULL.
   *cleP0 est la cle de P0. */
int  VCoordLireRef(_VCoord *vc, int iun, int datev, char *etiket, int ip2, int ip3, char *typvar,
                   float **p0, float **p0ls, int *ni, int *nj, int *cleP0);

/* pres[k*npts + i] : pression (hPa) au point i, pour le niveau ip1s[k]. */
int  VCoordPressions(_VCoord *vc, int npts, int nk, int *ip1s, float *p0, float *p0ls, float *pres);

/* Cherche l'enregistrement PX de chaque niveau, avec les memes attributs que le
   champ. Retourne VC_PX_ABSENT s'il en manque ; nbAbsents donne combien. */
int  VCoordChercherPX(int iun, int datev, char *etiket, int ip2, int ip3, char *typvar,
                      int nk, int *ip1s, int *cles, int *nbAbsents);

/* Lit en 32 bits l'enregistrement "cle". *fld est alloue ici. */
int  VCoordLireChamp(int cle, float **fld, int *ni, int *nj);

/* Position verticale, en indices de niveaux (1 a nk), de chaque pixel d'une coupe
   en pression. x et y ont largeur*hauteur valeurs ; les axes vont de xdeb a xfin
   et de ydeb a yfin (hPa), selon log(p) si logarithmique != 0. pres[k*ni + i]
   doit etre monotone en k, dans un sens ou l'autre. y vaut 0 sous la surface, et
   s'arrete au niveau le plus proche hors des niveaux du champ. */
void VCoordPixels(float *x, float *y, int largeur, int hauteur, float xdeb, float ydeb, float xfin, float yfin,
                  int logarithmique, float *pres, float *p0, int ni, int nk);

void VCoordLiberer(_VCoord *vc);

/* Message pour l'usager. langue : 0 = francais, 1 = anglais */
char *VCoordMessage(int code, int langue);

#endif
