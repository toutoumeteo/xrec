#include <stdlib.h>
#include <string.h>
#include <rmn.h>
#include <vcoord.h>

#define KIND_SIGMA    1   /* sigma, eta et hybride normalise */
#define KIND_HYBRIDE  5

static char *messages[][2] = {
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
   "Cannot compute pressure:\nread error or not enough memory."}
};

char *VCoordMessage(int code, int langue)
{
  int nbMessages = sizeof(messages) / sizeof(messages[0]);

  if (code < 0 || code >= nbMessages) code = VC_ERREUR_LECTURE;
  return messages[code][langue == 0 ? 0 : 1];
}

void VCoordLiberer(_VCoord *vc)
{
  if (vc->vgd != NULL) Cvgd_free(&vc->vgd);
  memset(vc, 0, sizeof(_VCoord));
}

int VCoordLire(_VCoord *vc, int iun, int kind, char grtyp, int ig1, int ig2)
{
  int ier = VGD_ERROR;
  int grilleLiee = (grtyp == 'Z' || grtyp == '#' || grtyp == 'Y' || grtyp == 'U');

  memset(vc, 0, sizeof(_VCoord));

  if (kind != KIND_SIGMA && kind != KIND_HYBRIDE) return VC_KIND_NON_SUPPORTE;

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

  /* Les coordonnees dont la reference n'est pas P0 donnent des hauteurs. */
  if (strncmp(vc->ref, "P0", 2) != 0)
    {
    VCoordLiberer(vc);
    return VC_KIND_NON_SUPPORTE;
    }

  return VC_OK;
}

static int LireChamp(int iun, int datev, char *etiket, int ip2, int ip3, char *typvar, char *nomvar,
                     float **fld, int *ni, int *nj, int codeAbsent)
{
  int cle, nk;

  *fld = NULL;
  cle = c_fstinf(iun, ni, nj, &nk, datev, etiket, -1, ip2, ip3, typvar, nomvar);
  if (cle < 0) return codeAbsent;

  *fld = (float *) malloc((size_t)*ni * *nj * nk * sizeof(float));
  if (*fld == NULL) return VC_ERREUR_LECTURE;

  if (c_fstluk((void *)*fld, cle, ni, nj, &nk) < 0)
    {
    free(*fld);
    *fld = NULL;
    return VC_ERREUR_LECTURE;
    }
  return VC_OK;
}

int VCoordLireRef(_VCoord *vc, int iun, int datev, char *etiket, int ip2, int ip3, char *typvar,
                  float **p0, float **p0ls, int *ni, int *nj)
{
  int code, niLS, njLS;

  *p0ls = NULL;
  code = LireChamp(iun, datev, etiket, ip2, ip3, typvar, vc->ref, p0, ni, nj, VC_REF_ABSENTE);
  if (code != VC_OK || vc->refLS[0] == '\0') return code;

  code = LireChamp(iun, datev, etiket, ip2, ip3, typvar, vc->refLS, p0ls, &niLS, &njLS, VC_REF_LS_ABSENTE);
  if (code == VC_OK && (niLS != *ni || njLS != *nj)) code = VC_ERREUR_LECTURE;

  if (code != VC_OK)
    {
    free(*p0);
    free(*p0ls);
    *p0 = NULL;
    *p0ls = NULL;
    }
  return code;
}

int VCoordPressions(_VCoord *vc, int npts, int nk, int *ip1s, float *p0, float *p0ls, float *pres)
{
  int ier;
  size_t i, n = (size_t)npts * nk;
  float *refPa, *refLSPa = NULL;

  if (vc->refLS[0] != '\0' && p0ls == NULL) return VC_REF_LS_ABSENTE;

  refPa = (float *) malloc(2 * (size_t)npts * sizeof(float));
  if (refPa == NULL) return VC_ERREUR_LECTURE;

  for (i=0; i < (size_t)npts; i++) refPa[i] = p0[i] * 100.0f;

  if (vc->refLS[0] != '\0')
    {
    refLSPa = refPa + npts;
    for (i=0; i < (size_t)npts; i++) refLSPa[i] = p0ls[i] * 100.0f;
    ier = Cvgd_levels_2ref(vc->vgd, npts, 1, nk, ip1s, pres, refPa, refLSPa, 0);
    }
  else
    {
    ier = Cvgd_levels(vc->vgd, npts, 1, nk, ip1s, pres, refPa, 0);
    }
  free(refPa);

  if (ier != VGD_OK) return VC_NIVEAU_INCONNU;

  for (i=0; i < n; i++) pres[i] *= 0.01f;
  return VC_OK;
}
