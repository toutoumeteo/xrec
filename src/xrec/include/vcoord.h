#ifndef VCOORD_H
#define VCOORD_H

/*
 Calcul de la pression, ou de la hauteur, sur les niveaux d'un champ avec la
 bibliotheque vgrid.

 Ce module ne depend ni de l'affichage ni de la structure _Champ. Les pressions
 y entrent et en sortent en hPa ; la conversion en Pa pour vgrid est interne.
 Les hauteurs sont en metres au-dessus du niveau de la mer.
*/

#include <vgrid.h>

#define VC_OK                   0
#define VC_KIND_NON_SUPPORTE    1  /* Coordonnee theta, etc. */
#define VC_PAS_DE_DESCRIPTEUR   2  /* Ni !!, ni HY/PT utilisables */
#define VC_REF_ABSENTE          3  /* P0, ou ME pour les hauteurs, absent du fichier */
#define VC_REF_LS_ABSENTE       4  /* P0LS ou MELS absent (coordonnee SLEVE) */
#define VC_NIVEAU_INCONNU       5  /* ip1 absent du descripteur */
#define VC_ERREUR_LECTURE       6  /* Lecture ou allocation impossible */
#define VC_AVERT_GRILLE         7  /* Avertissement seulement : voir grilleDifferente */
#define VC_CHAMP_ABSENT         8  /* PX ou GZ absent pour au moins un niveau */

typedef struct
{
  vgrid_descriptor *vgd;
  int  vcode;
  int  hauteur;               /* Les niveaux sont en m (21xxx) plutot qu'en hPa */
  int  grilleDifferente;      /* Le !! utilise n'est pas celui de la grille du champ */
  char ref[VGD_LEN_RFLD];     /* Champ de reference, P0 ou ME */
  char refLS[VGD_LEN_RFLS];   /* Champ de grande echelle ; vide si inutilise */
} _VCoord;

/* Lit le descripteur vertical des champs de type "kind" (selon convip).
   grtyp, ig1 et ig2 sont ceux du champ : ils servent a choisir le bon !!. */
int  VCoordLire(_VCoord *vc, int iun, int kind, char grtyp, int ig1, int ig2);

/* Lit P0 (hPa) ou ME (m), et P0LS ou MELS au besoin, sur la grille source. *ref
   et *refLS sont alloues ici et doivent etre liberes par l'appelant ; *refLS peut
   etre NULL. *cleRef est la cle de P0 ou ME. Si ME n'a pas les attributs du champ,
   un autre ME de meme etiquette est accepte. */
int  VCoordLireRef(_VCoord *vc, int iun, int datev, char *etiket, int ip2, int ip3, char *typvar,
                   float **ref, float **refLS, int *ni, int *nj, int *cleRef);

/* z[k*npts + i] : pression (hPa) ou hauteur (m) au point i, pour le niveau ip1s[k]. */
int  VCoordNiveaux(_VCoord *vc, int npts, int nk, int *ip1s, float *ref, float *refLS, float *z);

/* Cherche l'enregistrement nomvar (PX ou GZ) de chaque niveau, avec les memes
   attributs que le champ. Retourne VC_CHAMP_ABSENT s'il en manque ; nbAbsents
   donne combien. */
int  VCoordChercher(int iun, char *nomvar, int datev, char *etiket, int ip2, int ip3, char *typvar,
                    int nk, int *ip1s, int *cles, int *nbAbsents);

/* Lit en 32 bits l'enregistrement "cle". *fld est alloue ici. */
int  VCoordLireChamp(int cle, float **fld, int *ni, int *nj);

/* Position verticale, en indices de niveaux (1 a nk), de chaque pixel d'une coupe
   en pression (hPa), ou en hauteur (m) si hauteurs != 0. x et y ont
   largeur*hauteur valeurs ; les axes vont de xdeb a xfin et de ydeb a yfin, en
   log si logarithmique != 0. z[k*ni + i] doit etre monotone en k, dans un sens ou
   l'autre. y vaut 0 sous la surface (surf), et s'arrete au niveau le plus proche
   hors des niveaux du champ. */
void VCoordPixels(float *x, float *y, int largeur, int hauteur, float xdeb, float ydeb, float xfin, float yfin,
                  int logarithmique, int hauteurs, float *z, float *surf, int ni, int nk);

void VCoordLiberer(_VCoord *vc);

/* Message pour l'usager, pour l'affichage en pression ou, si hauteur != 0, en
   hauteur. langue : 0 = francais, 1 = anglais */
char *VCoordMessage(int code, int hauteur, int langue);

#endif
