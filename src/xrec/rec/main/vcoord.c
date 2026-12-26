#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <rmn.h>
#include <vcoord.h>

#define KIND_SIGMA    1   /* sigma, eta et hybride normalise */
#define KIND_HYBRIDE  5
#define KIND_HAUTEUR 21   /* hybride en hauteur, 21xxx */

/* Messages pour l'affichage en pression, selon le code */
static char *messagesPression[][2] = {
  {"", ""},

  {"Le calcul de la pression n'est pas disponible\npour cette coordonnee verticale.",
   "Pressure computation is not available\nfor this vertical coordinate."},

  {"Impossible de calculer la pression :\naucun descripteur vertical utilisable dans le fichier.\n\n"
   "Si vous avez cree un fichier partiel, assurez-vous\nde ne pas avoir oublie l'enregistrement !!\n"
   "(ou HY et PT pour les anciens fichiers).",
   "Cannot compute pressure:\nno usable vertical descriptor in the file.\n\n"
   "If you created a partial file, make sure\nyou did not forget the !! record\n"
   "(or HY and PT for older files)."},

  {"Impossible de calculer la pression :\nchamp de pression a la surface (P0) absent.\n\n"
   "Si vous avez cree un fichier partiel,\nassurez-vous d'y avoir inclus P0.",
   "Cannot compute pressure:\nsurface pressure field (P0) not found.\n\n"
   "If you created a partial file,\nmake sure it includes P0."},

  {"Impossible de calculer la pression :\nchamp P0LS absent (coordonnee SLEVE).\n\n"
   "Si vous avez cree un fichier partiel,\nassurez-vous d'y avoir inclus P0LS.",
   "Cannot compute pressure:\nP0LS field not found (SLEVE coordinate).\n\n"
   "If you created a partial file,\nmake sure it includes P0LS."},

  {"Impossible de calculer la pression :\ndes niveaux du champ sont absents\ndu descripteur vertical (!!).",
   "Cannot compute pressure:\nsome levels of the field are missing\nfrom the vertical descriptor (!!)."},

  {"Impossible de calculer la pression :\nerreur de lecture ou manque de memoire.",
   "Cannot compute pressure:\nread error or not enough memory."},

  {"Attention : le descripteur vertical (!!) du fichier\nn'est pas associe a la grille de ce champ.\n\n"
   "La pression est calculee avec ce descripteur.\nVerifiez que c'est le bon.",
   "Warning: the vertical descriptor (!!) in the file\nis not linked to the grid of this field.\n\n"
   "Pressure is computed with this descriptor.\nPlease check that it is the right one."},

  /* Avec le nombre de niveaux sans PX, le nombre de niveaux et le nom du champ */
  {"Impossible d'afficher en pression :\nPX est absent pour %d des %d niveaux de %s.\n\n"
   "Avec cette coordonnee de hauteur, la pression\nest lue dans le champ PX. Si vous avez cree un\n"
   "fichier partiel, assurez-vous d'y avoir inclus PX.",
   "Cannot display in pressure:\nPX is missing for %d of the %d levels of %s.\n\n"
   "With this height coordinate, pressure is read\nfrom the PX field. If you created a partial\n"
   "file, make sure it includes PX."}
};

/* Les memes, pour l'affichage en hauteur */
static char *messagesHauteur[][2] = {
  {"", ""},

  {"L'affichage en hauteur n'est pas disponible\npour cette coordonnee verticale.",
   "Height display is not available\nfor this vertical coordinate."},

  {"Impossible de calculer la hauteur :\naucun descripteur vertical utilisable dans le fichier.\n\n"
   "Si vous avez cree un fichier partiel, assurez-vous\nde ne pas avoir oublie l'enregistrement !!",
   "Cannot compute height:\nno usable vertical descriptor in the file.\n\n"
   "If you created a partial file, make sure\nyou did not forget the !! record"},

  {"Impossible de calculer la hauteur :\ntopographie (ME) absente.\n\n"
   "Si vous avez cree un fichier partiel,\nassurez-vous d'y avoir inclus ME.",
   "Cannot compute height:\ntopography (ME) not found.\n\n"
   "If you created a partial file,\nmake sure it includes ME."},

  {"Impossible de calculer la hauteur :\nchamp MELS absent (coordonnee SLEVE).\n\n"
   "Si vous avez cree un fichier partiel,\nassurez-vous d'y avoir inclus MELS.",
   "Cannot compute height:\nMELS field not found (SLEVE coordinate).\n\n"
   "If you created a partial file,\nmake sure it includes MELS."},

  {"Impossible de calculer la hauteur :\ndes niveaux du champ sont absents\ndu descripteur vertical (!!).",
   "Cannot compute height:\nsome levels of the field are missing\nfrom the vertical descriptor (!!)."},

  {"Impossible d'afficher en hauteur :\nerreur de lecture ou manque de memoire.",
   "Cannot display in height:\nread error or not enough memory."},

  {"Attention : le descripteur vertical (!!) du fichier\nn'est pas associe a la grille de ce champ.\n\n"
   "La hauteur est calculee avec ce descripteur.\nVerifiez que c'est le bon.",
   "Warning: the vertical descriptor (!!) in the file\nis not linked to the grid of this field.\n\n"
   "Height is computed with this descriptor.\nPlease check that it is the right one."},

  /* Avec le nombre de niveaux sans GZ, le nombre de niveaux et le nom du champ */
  {"Impossible d'afficher en hauteur :\nGZ est absent pour %d des %d niveaux de %s.\n\n"
   "Avec cette coordonnee de pression, la hauteur\nest lue dans le champ GZ. Si vous avez cree un\n"
   "fichier partiel, assurez-vous d'y avoir inclus GZ.",
   "Cannot display in height:\nGZ is missing for %d of the %d levels of %s.\n\n"
   "With this pressure coordinate, height is read\nfrom the GZ field. If you created a partial\n"
   "file, make sure it includes GZ."}
};

char *VCoordMessage(int code, int hauteur, int langue)
{
  int nbMessages = sizeof(messagesPression) / sizeof(messagesPression[0]);

  if (code < 0 || code >= nbMessages) code = VC_ERREUR_LECTURE;
  return (hauteur ? messagesHauteur : messagesPression)[code][langue == 0 ? 0 : 1];
}

void VCoordLiberer(_VCoord *vc)
{
  if (vc->vgd != NULL) Cvgd_free(&vc->vgd);
  memset(vc, 0, sizeof(_VCoord));
}

/* L'option REDUCTION32 de librmn, activee par xrec, fait lire en 32 bits les
   champs de 64 bits. Retourne l'ancienne valeur, a retablir ensuite. */
static int ChangerReduction32(int valeur)
{
  int ancienne = c_fstopl("REDUCTION32", 0, 2);

  c_fstopl("REDUCTION32", valeur, 0);
  return ancienne;
}

static int LireDescripteur(_VCoord *vc, int iun, int kind, char grtyp, int ig1, int ig2)
{
  int ier = VGD_ERROR;
  int ni, nj, nk;
  int grilleLiee = (grtyp == 'Z' || grtyp == '#' || grtyp == 'Y' || grtyp == 'U');

  memset(vc, 0, sizeof(_VCoord));

  if (kind != KIND_SIGMA && kind != KIND_HYBRIDE && kind != KIND_HAUTEUR) return VC_KIND_NON_SUPPORTE;

  /* Le !! associe a la grille du champ, s'il y en a un. */
  if (grilleLiee)
    {
    ier = Cvgd_new_read3(&vc->vgd, iun, -1, " ", ig1, ig2, -1, kind, -1, 1);
    if (ier != VGD_OK) VCoordLiberer(vc);
    }

  /* Sinon un !! unique, ou l'ancien encodage HY/PT. vgrid echoue si plusieurs
     !! differents conviennent.

     Il ne faut pas activer l'option ALLOW_SIGMA de vgrid : un fichier partiel
     dont on a oublie !!, HY ou PT serait pris pour du sigma, et les pressions
     seraient fausses sans que rien ne le signale. */
  if (ier != VGD_OK)
    {
    ier = Cvgd_new_read3(&vc->vgd, iun, -1, " ", -1, -1, -1, kind, -1, 1);

    /* Avec l'ancien encodage, il n'y a pas de lien avec la grille a verifier. */
    vc->grilleDifferente = (grilleLiee && c_fstinf(iun, &ni, &nj, &nk, -1, " ", -1, -1, -1, " ", "!!") >= 0);
    }

  if (ier != VGD_OK || Cvgd_get_int(vc->vgd, "VCOD", &vc->vcode, 1) != VGD_OK
      || Cvgd_get_char(vc->vgd, "RFLD", vc->ref, 1) != VGD_OK)
    {
    VCoordLiberer(vc);
    return VC_PAS_DE_DESCRIPTEUR;
    }

  if (!Cvgd_is_valid(vc->vgd, "ref_namel_valid")
      || Cvgd_get_char(vc->vgd, "RFLS", vc->refLS, 1) != VGD_OK)
    {
    vc->refLS[0] = '\0';
    }

  /* La reference est P0 (pression) ou ME (hauteur). */
  vc->hauteur = (kind == KIND_HAUTEUR);
  if (strncmp(vc->ref, vc->hauteur ? "ME" : "P0", 2) != 0)
    {
    VCoordLiberer(vc);
    return VC_KIND_NON_SUPPORTE;
    }

  return VC_OK;
}

int VCoordLire(_VCoord *vc, int iun, int kind, char grtyp, int ig1, int ig2)
{
  int code, reduction;

  /* La table du !! doit etre lue en 64 bits. */
  reduction = ChangerReduction32(0);
  code = LireDescripteur(vc, iun, kind, grtyp, ig1, ig2);
  ChangerReduction32(reduction);
  return code;
}

int VCoordLireChamp(int cle, float **fld, int *ni, int *nj)
{
  int nk, reduction, ier, bidon;
  char typvar[3] = "  ", nomvar[5] = "    ", etiket[13] = "            ", grtyp[2] = " ";

  *fld = NULL;
  if (c_fstprm(cle, &bidon, &bidon, &bidon, ni, nj, &nk, &bidon, &bidon, &bidon, &bidon, &bidon,
               typvar, nomvar, etiket, grtyp, &bidon, &bidon, &bidon, &bidon,
               &bidon, &bidon, &bidon, &bidon, &bidon, &bidon, &bidon) < 0) return VC_ERREUR_LECTURE;

  *fld = (float *) malloc((size_t)*ni * *nj * nk * sizeof(float));
  if (*fld == NULL) return VC_ERREUR_LECTURE;

  reduction = ChangerReduction32(1);
  ier = c_fstluk((void *)*fld, cle, ni, nj, &nk);
  ChangerReduction32(reduction);
  if (ier < 0)
    {
    free(*fld);
    *fld = NULL;
    return VC_ERREUR_LECTURE;
    }
  return VC_OK;
}

static int LireChamp(int iun, int datev, char *etiket, int ip2, int ip3, char *typvar, char *nomvar,
                     float **fld, int *ni, int *nj, int *cleFld, int codeAbsent)
{
  int cle, nk;

  *fld = NULL;
  cle = c_fstinf(iun, ni, nj, &nk, datev, etiket, -1, ip2, ip3, typvar, nomvar);
  if (cle < 0) return codeAbsent;
  *cleFld = cle;
  return VCoordLireChamp(cle, fld, ni, nj);
}

int VCoordChercher(int iun, char *nomvar, int datev, char *etiket, int ip2, int ip3, char *typvar,
                   int nk, int *ip1s, int *cles, int *nbAbsents)
{
  int k, ni, nj, nkFld;

  *nbAbsents = 0;
  for (k=0; k < nk; k++)
    {
    cles[k] = c_fstinf(iun, &ni, &nj, &nkFld, datev, etiket, ip1s[k], ip2, ip3, typvar, nomvar);
    if (cles[k] < 0) (*nbAbsents)++;
    }
  return *nbAbsents == 0 ? VC_OK : VC_CHAMP_ABSENT;
}

int VCoordLireRef(_VCoord *vc, int iun, int datev, char *etiket, int ip2, int ip3, char *typvar,
                  float **ref, float **refLS, int *ni, int *nj, int *cleRef)
{
  int code, niLS, njLS, nk, cleLS, bidon;
  char typvarRef[3] = "  ", nomvar[5] = "    ", etiketRef[13] = "            ", grtyp[2] = " ";

  *refLS = NULL;
  code = LireChamp(iun, datev, etiket, ip2, ip3, typvar, vc->ref, ref, ni, nj, cleRef, VC_REF_ABSENTE);

  /* La topographie ne change pas avec le temps : elle peut n'etre ecrite qu'une
     fois, avec la date et le type de l'analyse. */
  if (code == VC_REF_ABSENTE && vc->hauteur)
    {
    code = LireChamp(iun, -1, etiket, -1, -1, " ", vc->ref, ref, ni, nj, cleRef, VC_REF_ABSENTE);
    }
  if (code != VC_OK || vc->refLS[0] == '\0') return code;

  /* La reference de grande echelle doit accompagner celle qu'on vient de lire. */
  if (c_fstprm(*cleRef, &bidon, &bidon, &bidon, ni, nj, &nk, &bidon, &bidon, &bidon, &ip2, &ip3,
               typvarRef, nomvar, etiketRef, grtyp, &bidon, &bidon, &bidon, &bidon,
               &bidon, &bidon, &bidon, &bidon, &datev, &bidon, &bidon) < 0) code = VC_ERREUR_LECTURE;
  if (code == VC_OK)
    {
    code = LireChamp(iun, datev, etiketRef, ip2, ip3, typvarRef, vc->refLS, refLS, &niLS, &njLS, &cleLS, VC_REF_LS_ABSENTE);
    }
  if (code == VC_OK && (niLS != *ni || njLS != *nj)) code = VC_ERREUR_LECTURE;

  if (code != VC_OK)
    {
    free(*ref);
    free(*refLS);
    *ref = NULL;
    *refLS = NULL;
    }
  return code;
}

int VCoordNiveaux(_VCoord *vc, int npts, int nk, int *ip1s, float *ref, float *refLS, float *z)
{
  int ier;
  size_t i, n = (size_t)npts * nk;
  float *refVgrid, *refLSVgrid = NULL;
  float facteur = vc->hauteur ? 1.0f : 100.0f;   /* vgrid utilise des Pa et des m */

  if (vc->refLS[0] != '\0' && refLS == NULL) return VC_REF_LS_ABSENTE;

  refVgrid = (float *) malloc(2 * (size_t)npts * sizeof(float));
  if (refVgrid == NULL) return VC_ERREUR_LECTURE;

  for (i=0; i < (size_t)npts; i++) refVgrid[i] = ref[i] * facteur;

  if (vc->refLS[0] != '\0')
    {
    refLSVgrid = refVgrid + npts;
    for (i=0; i < (size_t)npts; i++) refLSVgrid[i] = refLS[i] * facteur;
    ier = Cvgd_levels_2ref(vc->vgd, npts, 1, nk, ip1s, z, refVgrid, refLSVgrid, 0);
    }
  else
    {
    ier = Cvgd_levels(vc->vgd, npts, 1, nk, ip1s, z, refVgrid, 0);
    }
  free(refVgrid);

  if (ier != VGD_OK) return VC_NIVEAU_INCONNU;

  if (!vc->hauteur)
    {
    for (i=0; i < n; i++) z[i] *= 0.01f;
    }
  return VC_OK;
}

void VCoordPixels(float *x, float *y, int largeur, int hauteur, float xdeb, float ydeb, float xfin, float yfin,
                  int logarithmique, int hauteurs, float *z, float *surf, int ni, int nk)
{
  int i, j, k, ix, haut, bas, sens;
  float dx, xx, psurf, p, frac;
  float s = hauteurs ? -1.0f : 1.0f;   /* pour que p diminue toujours en montant */
  float y1 = s * (logarithmique ? logf(ydeb) : ydeb);
  float y2 = s * (logarithmique ? logf(yfin) : yfin);
  float *col = (float *) malloc(nk * sizeof(float));

  if (col == NULL)
    {
    memset(x, 0, (size_t)largeur * hauteur * sizeof(float));
    memset(y, 0, (size_t)largeur * hauteur * sizeof(float));
    return;
    }

  /* bas et haut : premier et dernier niveau en montant dans l'atmosphere */
  bas  = (s*z[0] >= s*z[(size_t)(nk-1)*ni]) ? 0 : nk-1;
  haut = nk-1 - bas;
  sens = (bas == 0) ? 1 : -1;

  for (i=0; i < largeur; i++)
    {
    xx = xdeb + (largeur > 1 ? (xfin-xdeb) * i / (largeur-1) : 0.0f);
    ix = (int)xx;
    ix = ix < 1 ? 1 : (ix > ni-1 ? ni-1 : ix);
    dx = xx - ix;

    psurf = surf[ix-1] + (surf[ix]-surf[ix-1])*dx;
    psurf = s * (logarithmique ? logf(psurf) : psurf);
    for (k=0; k < nk; k++)
      {
      col[k] = z[(size_t)k*ni + ix-1] + (z[(size_t)k*ni + ix] - z[(size_t)k*ni + ix-1])*dx;
      col[k] = s * (logarithmique ? logf(col[k]) : col[k]);
      }

    k = bas;
    for (j=0; j < hauteur; j++)
      {
      p = y1 + (hauteur > 1 ? (y2-y1) * j / (hauteur-1) : 0.0f);
      x[(size_t)j*largeur + i] = xx;

      if (p > psurf)
        {
        y[(size_t)j*largeur + i] = 0.0f;
        continue;
        }

      /* p varie peu d'un pixel a l'autre : on repart du dernier intervalle. */
      while (k != bas  && p > col[k]) k -= sens;
      while (k != haut && p <= col[k+sens]) k += sens;

      if (k == haut || p >= col[k])
        {
        frac = 0.0f;
        }
      else
        {
        frac = (col[k] - p) / (col[k] - col[k+sens]);
        }
      y[(size_t)j*largeur + i] = (float)(k+1) + sens*frac;
      }
    }
  free(col);
}
