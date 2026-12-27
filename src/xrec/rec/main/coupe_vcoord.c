/* Pression ou hauteur sur les niveaux des coupes et des profils verticaux.

   Tous les affichages en pression ou en hauteur (profil, contours, couleurs,
   limites de l'axe) utilisent les valeurs preparees ici. Selon la coordonnee du
   champ, elles sont calculees par vcoord.c, donc par vgrid, ou lues dans le
   fichier :

                                    en pression (hPa)    en hauteur (m)
      sigma, hybride                vgrid et P0          GZ
      pression                      (native)             GZ
      hauteur hybride (21xxx)       PX                   vgrid et ME
      metres                        -                    (native)              */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/time.h>
#include <xinit.h>
#include <rmn.h>
#include <wgl.h>
#include <rec.h>
#include <rec_functions.h>
#include <vcoord.h>

extern int echelle;
extern _XContour xc;
extern Widget pcpStop;

#define HAUTEUR_MIN_LOG 10.0f   /* m */

#define LECTURE_ANNULEE  -1     /* Bouton STOP ; s'ajoute aux codes de vcoord.h */
#define DELAI_PROGRESSION 0.3   /* Une lecture plus courte (s) n'affiche pas de barre */

struct _CoupeVCoord
{
  int coord;            /* PRES_VCOORD ou HEIGHT_VCOORD */
  int code;             /* VC_OK, ou la raison pour laquelle le calcul n'est pas possible */
  int nk;
  int *ip1s;            /* Dans le meme ordre que coupe.niveauxCoupe */
  float *surf, *surfLS; /* P0 et P0LS (hPa), ou ME et MELS (m), sur la grille d'affichage ; NULL si absent */
  float *z;             /* PX (hPa) ou GZ (m) sur la grille d'affichage, nk niveaux ; NULL avec vgrid */
  int nbAbsents;        /* Niveaux sans PX ou GZ */
  float zMin, zMax;     /* Limites de l'axe */
  _VCoord vc;
};

void CoupeVCoordLiberer(_Champ *champ)
{
  struct _CoupeVCoord *cv = champ->coupe.vcoord;

  if (cv == NULL) return;
  VCoordLiberer(&cv->vc);
  free(cv->ip1s);
  free(cv->surf);
  free(cv->surfLS);
  free(cv->z);
  free(cv);
  champ->coupe.vcoord = NULL;
}

/* Interpole un champ a la grille d'affichage. Sa propre grille est utilisee :
   elle peut etre differente de celle du champ affiche (UU, VV). */
static int Interpoler(_Champ *champ, int cle, float *fld, float *sortie)
{
  int gdin, gdout, ancienGdin;
  _Champ src;

  memset(&src, 0, sizeof(src));
  src.cle = cle;
  src.iun = champ->iun;
  FldMgrGetFstPrm(&src);

  ancienGdin = c_ezgetgdin();
  gdout = c_ezgetgdout();
  gdin = c_ezqkdef(src.src.ni, src.src.nj, src.src.grtyp, src.src.ig1, src.src.ig2, src.src.ig3, src.src.ig4, champ->iun);
  if (gdin < 0) return VC_ERREUR_LECTURE;

  c_ezdefset(gdout, gdin);
  c_ezsint(sortie, fld);
  if (ancienGdin >= 0) c_ezdefset(gdout, ancienGdin);
  return VC_OK;
}

static int InterpolerRef(_Champ *champ, struct _CoupeVCoord *cv)
{
  int code, cle, ni, nj;
  size_t npts = (size_t)champ->dst.ni * champ->dst.nj;
  float *surf = NULL, *surfLS = NULL;

  code = VCoordLireRef(&cv->vc, champ->iun, champ->datev, champ->etiket, champ->ip2, champ->ip3, champ->typvar,
                       &surf, &surfLS, &ni, &nj, &cle);
  if (code != VC_OK) return code;

  cv->surf = (float *) malloc(npts * sizeof(float));
  if (surfLS != NULL) cv->surfLS = (float *) malloc(npts * sizeof(float));
  if (cv->surf == NULL || (surfLS != NULL && cv->surfLS == NULL)) code = VC_ERREUR_LECTURE;

  /* P0LS est sur la meme grille que P0, et MELS que ME. */
  if (code == VC_OK) code = Interpoler(champ, cle, surf, cv->surf);
  if (code == VC_OK && surfLS != NULL) code = Interpoler(champ, cle, surfLS, cv->surfLS);

  free(surf);
  free(surfLS);
  return code;
}

/* L'axe commence a la surface : la plus grande pression ou la plus petite hauteur. */
static void LimiterALaSurface(_Champ *champ, struct _CoupeVCoord *cv)
{
  int un = 1, npts = champ->dst.ni * champ->dst.nj;
  float surfMin, surfMax;

  f77name(aminmax)(&surfMin, &surfMax, cv->surf, &npts, &un);
  if (cv->coord == HEIGHT_VCOORD) cv->zMin = surfMin;
  else                            cv->zMax = surfMax;
}

static double Maintenant()
{
  struct timeval t;

  gettimeofday(&t, NULL);
  return t.tv_sec + 1.0e-6 * t.tv_usec;
}

/* Etat de l'affichage pendant la lecture de PX ou de GZ */
typedef struct
{
  double debut;
  int cadreTrace;
  int fenetre;                /* A retablir a la fin */
  int enTrainDeDessiner;      /* Idem */
} _Progression;

/* c_wglanul traite tous les evenements en attente. Jusqu'a TerminerProgression,
   seuls les boutons STOP repondent : un autre bouton pourrait liberer le champ ou
   les niveaux en cours de lecture. */
static void DebuterProgression(_Progression *prog)
{
  int fenetreCoupe, largeur, hauteur;

  prog->debut = Maintenant();
  prog->cadreTrace = 0;
  prog->fenetre = c_wglgacw();
  prog->enTrainDeDessiner = xc.statuts[EN_TRAIN_DE_DESSINER];

  XtAddGrab(xc.stop, True, False);
  if (pcpStop != NULL) XtAddGrab(pcpStop, False, False);
  xc.statuts[EN_TRAIN_DE_DESSINER] = TRUE;   /* Aucun trace ne doit commencer */
  xc.annulationDemandee = FALSE;
  AfficherBoutonAnnulation();

  CoupeMgrGetFenetreCoupeID(&fenetreCoupe);
  if (fenetreCoupe)
    {
    c_wglsetw(fenetreCoupe);
    c_wglgwz(&largeur, &hauteur);
    c_wglcmi(0, 0, largeur-1, hauteur-1);
    }
}

/* k+1 niveaux sont lus. Retourne vrai si l'usager a demande d'arreter. */
static int MontrerProgression(_Progression *prog, char *texte, int k, int nk)
{
  if (prog->cadreTrace || Maintenant() - prog->debut > DELAI_PROGRESSION)
    {
    FldMgrMessageProgression(texte, k, nk, !prog->cadreTrace);
    prog->cadreTrace = 1;
    }
  return c_wglanul();
}

static void TerminerProgression(_Progression *prog)
{
  if (prog->fenetre > 0) c_wglsetw(prog->fenetre);   /* Traite aussi les evenements */
  EnleverBoutonAnnulation();
  xc.annulationDemandee = FALSE;   /* Sinon la coupe ne serait pas redessinee */
  xc.statuts[EN_TRAIN_DE_DESSINER] = prog->enTrainDeDessiner;
  XtRemoveGrab(xc.stop);   /* Et ceux ajoutes apres lui */
}

/* La pression n'est pas calculable en coordonnee de hauteur, ni la hauteur en
   coordonnee de pression, mais le modele peut les avoir ecrites dans PX et GZ.
   Il les faut pour tous les niveaux du champ. */
static int LireNiveaux(_Champ *champ, struct _CoupeVCoord *cv)
{
  int code, k, ni, nj, un = 1;
  int npts = champ->dst.ni * champ->dst.nj;
  int hauteur = (cv->coord == HEIGHT_VCOORD);
  int *cles;
  size_t i;
  float zmin, zmax, *fld;
  char texte[80];
  char *lecture[2][2] = {{"Lecture de PX pour afficher %s en pression", "Lecture de GZ pour afficher %s en hauteur"},
                         {"Reading PX to display %s in pressure", "Reading GZ to display %s in height"}};
  _Progression prog;

  cles = (int *) malloc(cv->nk * sizeof(int));
  if (cles == NULL) return VC_ERREUR_LECTURE;

  code = VCoordChercher(champ->iun, hauteur ? "GZ" : "PX", champ->datev, champ->etiket, champ->ip2, champ->ip3,
                        champ->typvar, cv->nk, cv->ip1s, cles, &cv->nbAbsents);
  if (code == VC_OK)
    {
    cv->z = (float *) malloc((size_t)npts * cv->nk * sizeof(float));
    if (cv->z == NULL) code = VC_ERREUR_LECTURE;
    }

  if (code != VC_OK)
    {
    free(cles);
    return code;
    }

  snprintf(texte, sizeof(texte), lecture[c_getulng() == 0 ? 0 : 1][hauteur], champ->nomvar);
  DebuterProgression(&prog);
  for (k=0; k < cv->nk && code == VC_OK; k++)
    {
    code = VCoordLireChamp(cles[k], &fld, &ni, &nj);
    if (code != VC_OK) break;
    code = Interpoler(champ, cles[k], fld, &cv->z[(size_t)k*npts]);
    free(fld);

    if (hauteur)   /* GZ est en decametres */
      {
      for (i=(size_t)k*npts; i < (size_t)(k+1)*npts; i++) cv->z[i] *= 10.0f;
      }

    f77name(aminmax)(&zmin, &zmax, &cv->z[(size_t)k*npts], &npts, &un);
    if (k == 0 || zmin < cv->zMin) cv->zMin = zmin;
    if (k == 0 || zmax > cv->zMax) cv->zMax = zmax;

    if (MontrerProgression(&prog, texte, k, cv->nk) && code == VC_OK) code = LECTURE_ANNULEE;
    }
  TerminerProgression(&prog);
  free(cles);
  if (code != VC_OK) return code;

  /* P0 ou ME ne sert ici qu'au relief : on s'en passe s'il est absent. */
  strcpy(cv->vc.ref, hauteur ? "ME  " : "P0  ");
  cv->vc.hauteur = hauteur;
  code = InterpolerRef(champ, cv);
  if (code == VC_REF_ABSENTE) return VC_OK;
  if (code == VC_OK) LimiterALaSurface(champ, cv);
  return code;
}

static int Preparer(_Champ *champ, struct _CoupeVCoord *cv)
{
  int code, i, haut, un = 1;
  int npts = champ->dst.ni * champ->dst.nj;
  float *sommet;
  _Champ niveau;

  cv->nk = champ->coupe.nbNiveauxCoupe;
  cv->ip1s = (int *) malloc(cv->nk * sizeof(int));
  if (cv->ip1s == NULL) return VC_ERREUR_LECTURE;

  for (i=0; i < cv->nk; i++)
    {
    memset(&niveau, 0, sizeof(niveau));
    niveau.cle = champ->coupe.clesNiveaux[i];
    niveau.iun = champ->iun;
    FldMgrGetFstPrm(&niveau);
    cv->ip1s[i] = niveau.ip1;
    }

  /* Voir le tableau au debut du fichier */
  switch (champ->coordonneeVerticale)
    {
    case SIGMA:
    case HYBRIDE:
    if (cv->coord == HEIGHT_VCOORD) return LireNiveaux(champ, cv);
    break;

    case PRESSION:
    return LireNiveaux(champ, cv);

    case HYBRIDE_HAUTEUR:
    if (cv->coord == PRES_VCOORD) return LireNiveaux(champ, cv);
    break;

    default:
    return VC_KIND_NON_SUPPORTE;
    }

  code = VCoordLire(&cv->vc, champ->iun, champ->coordonneeVerticale, champ->src.grtyp[0], champ->src.ig1, champ->src.ig2);
  if (code != VC_OK) return code;

  code = InterpolerRef(champ, cv);
  if (code != VC_OK) return code;

  sommet = (float *) malloc((size_t)npts * sizeof(float));
  if (sommet == NULL) return VC_ERREUR_LECTURE;

  /* Un seul point suffit pour verifier que tous les niveaux sont connus. L'axe
     va ensuite de la surface au sommet le plus haut. */
  for (i=0; i < cv->nk && code == VC_OK; i++)
    {
    code = VCoordNiveaux(&cv->vc, 1, 1, &cv->ip1s[i], cv->surf, cv->surfLS, sommet);
    }
  if (code == VC_OK)
    {
    /* Les niveaux sont ranges du plus grand au plus petit. */
    haut = cv->vc.hauteur ? 0 : cv->nk-1;
    code = VCoordNiveaux(&cv->vc, npts, 1, &cv->ip1s[haut], cv->surf, cv->surfLS, sommet);
    }
  if (code == VC_OK)
    {
    f77name(aminmax)(&cv->zMin, &cv->zMax, sommet, &npts, &un);
    LimiterALaSurface(champ, cv);
    }
  free(sommet);
  return code;
}

/* Vrai si les niveaux du champ sont deja dans la coordonnee choisie */
static int DejaDansCetteCoord(_Champ *champ, int coord)
{
  return (coord == PRES_VCOORD   && champ->coordonneeVerticale == PRESSION)
      || (coord == HEIGHT_VCOORD && champ->coordonneeVerticale == METRES);
}

/* Vrai si le champ doit etre affiche en pression ou en hauteur plutot que selon ses niveaux */
int CoupeVCoordActive(_Champ *champ)
{
  int coord = GetSelectedVertCoord();

  if (coord == NATIVE_VCOORD || DejaDansCetteCoord(champ, coord)) return 0;
  return champ->coordonneeVerticale == SIGMA || champ->coordonneeVerticale == HYBRIDE
      || champ->coordonneeVerticale == HYBRIDE_HAUTEUR || champ->coordonneeVerticale == PRESSION;
}

/* Faux si le fichier ne permet pas de tracer le relief (P0 ou ME absent) */
int CoupeVCoordReliefConnu(_Champ *champ)
{
  return champ->coupe.vcoord != NULL && champ->coupe.vcoord->surf != NULL;
}

/* Au niveau de la mer et au-dessous, une hauteur n'a pas de logarithme : en
   echelle log, l'axe des hauteurs commence a HAUTEUR_MIN_LOG. */
void CoupeVCoordLimiterLog(float *zMin)
{
  if (GetSelectedVertCoord() == HEIGHT_VCOORD && echelle == LOG && *zMin < HAUTEUR_MIN_LOG) *zMin = HAUTEUR_MIN_LOG;
}

/* Prepare le calcul pour tous les champs de la coupe. S'il est impossible,
   avertit l'usager et revient a la coordonnee native. Y revient aussi, sans
   avertissement, si l'usager arrete la lecture. */
void CoupeVCoordVerifier()
{
  int n, code = VC_OK, avertir = 0;
  int lng = c_getulng();
  int coord = GetSelectedVertCoord();
  int hauteur = (coord == HEIGHT_VCOORD);
  char message[512];
  struct _CoupeVCoord *cv;
  _Champ *champ;

  if (coord == NATIVE_VCOORD || CoupeMgrGetDimensionCoupe() != ZP) return;

  for (n=0; n < FldMgrGetNbChampsActifs() && code == VC_OK; n++)
    {
    FldMgrGetChamp(&champ, n);
    if (champ->coupe.coupeValide != 1 || DejaDansCetteCoord(champ, coord)) continue;

    /* Ce qui a ete prepare pour l'autre coordonnee ne sert plus. */
    if (champ->coupe.vcoord != NULL && champ->coupe.vcoord->coord != coord) CoupeVCoordLiberer(champ);

    if (champ->coupe.vcoord == NULL)
      {
      cv = (struct _CoupeVCoord *) calloc(1, sizeof(struct _CoupeVCoord));
      if (cv == NULL)
        {
        code = VC_ERREUR_LECTURE;
        break;
        }
      champ->coupe.vcoord = cv;
      cv->coord = coord;
      cv->code = Preparer(champ, cv);
      if (cv->code == VC_OK)
        {
        champ->coupe.niveauVCoordMin = cv->zMin;
        champ->coupe.niveauVCoordMax = cv->zMax;
        if (cv->vc.grilleDifferente) avertir = 1;
        }
      }
    code = champ->coupe.vcoord->code;
    }

  if (code == LECTURE_ANNULEE)
    {
    CoupeVCoordLiberer(champ);   /* Pour tout relire a la prochaine demande */
    PcpForcerCoordNative();
    }
  else if (code != VC_OK)
    {
    PcpForcerCoordNative();
    if (code == VC_CHAMP_ABSENT)
      {
      snprintf(message, sizeof(message), VCoordMessage(code, hauteur, lng), champ->coupe.vcoord->nbAbsents,
               champ->coupe.vcoord->nk, champ->nomvar);
      }
    else
      {
      snprintf(message, sizeof(message), "%s", VCoordMessage(code, hauteur, lng));
      }
    MessageAvertissement(message, AVERTISSEMENT);
    }
  else if (avertir)
    {
    MessageAvertissement(VCoordMessage(VC_AVERT_GRILLE, hauteur, lng), AVERTISSEMENT);
    }
}

/* Pressions (hPa) ou hauteurs (m) le long de la coupe, dans l'ordre de
   coupe.niveauxCoupe : z[k*niCoupe + i]. La valeur a la surface est mise dans
   surfCoupe[niCoupe] s'il n'est pas NULL ; sans P0 ou ME, c'est celle du niveau
   le plus bas. Le resultat doit etre libere par l'appelant ; NULL si le calcul
   n'est pas possible. */
float *CoupeVCoordCalculer(_Champ *champ, float *surfCoupe)
{
  struct _CoupeVCoord *cv = champ->coupe.vcoord;
  int i, k, ni = champ->coupe.niCoupe, un = 1;
  float *surf, *surfLS, *z, z1, z2;

  if (cv == NULL || cv->code != VC_OK || cv->coord != GetSelectedVertCoord()) return NULL;

  surf = (float *) malloc(2 * (size_t)ni * sizeof(float));
  z = (float *) malloc((size_t)ni * cv->nk * sizeof(float));
  if (surf == NULL || z == NULL)
    {
    free(surf);
    free(z);
    return NULL;
    }

  surfLS = surf + ni;
  if (cv->surf != NULL)
    {
    f77name(ez_rgdint_1_nw)(surf, champ->coupe.x, champ->coupe.y, &ni, cv->surf, &champ->dst.ni, &un, &champ->dst.nj);
    }
  if (cv->surfLS != NULL)
    {
    f77name(ez_rgdint_1_nw)(surfLS, champ->coupe.x, champ->coupe.y, &ni, cv->surfLS, &champ->dst.ni, &un, &champ->dst.nj);
    }

  if (cv->z != NULL)
    {
    for (k=0; k < cv->nk; k++)
      {
      f77name(ez_rgdint_1_nw)(&z[(size_t)k*ni], champ->coupe.x, champ->coupe.y, &ni,
                              &cv->z[(size_t)k*champ->dst.ni*champ->dst.nj], &champ->dst.ni, &un, &champ->dst.nj);
      }
    if (cv->surf == NULL)
      {
      for (i=0; i < ni; i++)
        {
        z1 = z[i];
        z2 = z[(size_t)(cv->nk-1)*ni + i];
        surf[i] = ((z1 > z2) == (cv->coord == PRES_VCOORD)) ? z1 : z2;
        }
      }
    }
  else if (VCoordNiveaux(&cv->vc, ni, cv->nk, cv->ip1s, surf, cv->surfLS != NULL ? surfLS : NULL, z) != VC_OK)
    {
    free(z);
    z = NULL;
    }

  /* Voir CoupeVCoordLimiterLog : ces valeurs sont sous le bas de l'axe. */
  if (z != NULL && cv->coord == HEIGHT_VCOORD && echelle == LOG)
    {
    for (i=0; i < ni*cv->nk; i++) if (z[i] < 0.1f*HAUTEUR_MIN_LOG) z[i] = 0.1f*HAUTEUR_MIN_LOG;
    for (i=0; i < ni; i++) if (surf[i] < 0.1f*HAUTEUR_MIN_LOG) surf[i] = 0.1f*HAUTEUR_MIN_LOG;
    }

  if (z != NULL && surfCoupe != NULL) memcpy(surfCoupe, surf, ni * sizeof(float));
  free(surf);
  return z;
}
