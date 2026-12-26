/* Pression sur les niveaux des coupes et des profils verticaux.

   Tous les affichages en pression (profil, contours, couleurs, limites de
   l'axe) utilisent les valeurs preparees ici. Elles sont calculees par vcoord.c,
   donc par vgrid, ou lues dans PX pour les coordonnees de hauteur (21xxx). */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <xinit.h>
#include <rmn.h>
#include <rec.h>
#include <rec_functions.h>
#include <vcoord.h>

struct _PresCoupe
{
  int code;             /* VC_OK, ou la raison pour laquelle la pression n'est pas disponible */
  int nk;
  int *ip1s;            /* Dans le meme ordre que coupe.niveauxCoupe */
  float *p0, *p0ls;     /* hPa, sur la grille d'affichage ; NULL si absent */
  float *px;            /* PX (hPa) sur la grille d'affichage, nk niveaux ; NULL avec vgrid */
  int nbAbsents;        /* Niveaux sans PX */
  float presMin, presMax;
  _VCoord vc;
};

void CoupePresLiberer(_Champ *champ)
{
  struct _PresCoupe *pc = champ->coupe.pression;

  if (pc == NULL) return;
  VCoordLiberer(&pc->vc);
  free(pc->ip1s);
  free(pc->p0);
  free(pc->p0ls);
  free(pc->px);
  free(pc);
  champ->coupe.pression = NULL;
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

static int InterpolerRef(_Champ *champ, struct _PresCoupe *pc)
{
  int code, cle, ni, nj;
  size_t npts = (size_t)champ->dst.ni * champ->dst.nj;
  float *p0 = NULL, *p0ls = NULL;

  code = VCoordLireRef(&pc->vc, champ->iun, champ->datev, champ->etiket, champ->ip2, champ->ip3, champ->typvar,
                       &p0, &p0ls, &ni, &nj, &cle);
  if (code != VC_OK) return code;

  pc->p0 = (float *) malloc(npts * sizeof(float));
  if (p0ls != NULL) pc->p0ls = (float *) malloc(npts * sizeof(float));
  if (pc->p0 == NULL || (p0ls != NULL && pc->p0ls == NULL)) code = VC_ERREUR_LECTURE;

  /* P0LS est sur la meme grille que P0. */
  if (code == VC_OK) code = Interpoler(champ, cle, p0, pc->p0);
  if (code == VC_OK && p0ls != NULL) code = Interpoler(champ, cle, p0ls, pc->p0ls);

  free(p0);
  free(p0ls);
  return code;
}

/* Coordonnees de hauteur : la pression n'est pas calculable, mais le modele peut
   l'avoir ecrite dans PX. Il la faut pour tous les niveaux du champ. */
static int PreparerPX(_Champ *champ, struct _PresCoupe *pc)
{
  int code, k, ni, nj, un = 1;
  int npts = champ->dst.ni * champ->dst.nj;
  int *cles;
  float pmin, pmax, *px;

  cles = (int *) malloc(pc->nk * sizeof(int));
  if (cles == NULL) return VC_ERREUR_LECTURE;

  code = VCoordChercherPX(champ->iun, champ->datev, champ->etiket, champ->ip2, champ->ip3, champ->typvar,
                          pc->nk, pc->ip1s, cles, &pc->nbAbsents);
  if (code == VC_OK)
    {
    pc->px = (float *) malloc((size_t)npts * pc->nk * sizeof(float));
    if (pc->px == NULL) code = VC_ERREUR_LECTURE;
    }

  for (k=0; k < pc->nk && code == VC_OK; k++)
    {
    code = VCoordLireChamp(cles[k], &px, &ni, &nj);
    if (code != VC_OK) break;
    code = Interpoler(champ, cles[k], px, &pc->px[(size_t)k*npts]);
    free(px);

    f77name(aminmax)(&pmin, &pmax, &pc->px[(size_t)k*npts], &npts, &un);
    if (k == 0 || pmin < pc->presMin) pc->presMin = pmin;
    if (k == 0 || pmax > pc->presMax) pc->presMax = pmax;
    }
  free(cles);
  if (code != VC_OK) return code;

  /* P0 ne sert qu'au relief : on s'en passe s'il est absent. */
  strcpy(pc->vc.ref, "P0  ");
  code = InterpolerRef(champ, pc);
  if (code == VC_REF_ABSENTE) return VC_OK;
  if (code == VC_OK) f77name(aminmax)(&pmin, &pc->presMax, pc->p0, &npts, &un);
  return code;
}

static int Preparer(_Champ *champ, struct _PresCoupe *pc)
{
  int code, i, un = 1;
  int npts = champ->dst.ni * champ->dst.nj;
  float bidon, *sommet;
  _Champ niveau;

  pc->nk = champ->coupe.nbNiveauxCoupe;
  pc->ip1s = (int *) malloc(pc->nk * sizeof(int));
  if (pc->ip1s == NULL) return VC_ERREUR_LECTURE;

  for (i=0; i < pc->nk; i++)
    {
    memset(&niveau, 0, sizeof(niveau));
    niveau.cle = champ->coupe.clesNiveaux[i];
    niveau.iun = champ->iun;
    FldMgrGetFstPrm(&niveau);
    pc->ip1s[i] = niveau.ip1;
    }

  if (champ->coordonneeVerticale == HYBRIDE_HAUTEUR) return PreparerPX(champ, pc);

  code = VCoordLire(&pc->vc, champ->iun, champ->coordonneeVerticale, champ->src.grtyp[0], champ->src.ig1, champ->src.ig2);
  if (code != VC_OK) return code;

  code = InterpolerRef(champ, pc);
  if (code != VC_OK) return code;

  sommet = (float *) malloc((size_t)npts * sizeof(float));
  if (sommet == NULL) return VC_ERREUR_LECTURE;

  /* Un seul point suffit pour verifier que tous les niveaux sont connus. L'axe
     va ensuite du sommet le plus haut a la plus grande pression a la surface. */
  for (i=0; i < pc->nk && code == VC_OK; i++)
    {
    code = VCoordPressions(&pc->vc, 1, 1, &pc->ip1s[i], pc->p0, pc->p0ls, sommet);
    }
  if (code == VC_OK)
    {
    code = VCoordPressions(&pc->vc, npts, 1, &pc->ip1s[pc->nk-1], pc->p0, pc->p0ls, sommet);
    }
  if (code == VC_OK)
    {
    f77name(aminmax)(&pc->presMin, &bidon, sommet, &npts, &un);
    f77name(aminmax)(&bidon, &pc->presMax, pc->p0, &npts, &un);
    }
  free(sommet);
  return code;
}

/* Vrai si le champ doit etre affiche en pression plutot que selon ses niveaux */
int CoupePresActive(_Champ *champ)
{
  if (GetSelectedVertCoord() != PRES_VCOORD) return 0;
  return champ->coordonneeVerticale == SIGMA || champ->coordonneeVerticale == HYBRIDE
      || champ->coordonneeVerticale == HYBRIDE_HAUTEUR;
}

/* Faux si le fichier ne permet pas de tracer le relief (P0 absent) */
int CoupePresReliefConnu(_Champ *champ)
{
  return champ->coupe.pression != NULL && champ->coupe.pression->p0 != NULL;
}

/* Prepare le calcul pour tous les champs de la coupe. S'il est impossible,
   avertit l'usager et revient a la coordonnee native. */
void CoupePresVerifier()
{
  int n, code = VC_OK, avertir = 0;
  int lng = c_getulng();
  char message[512];
  _Champ *champ;

  if (GetSelectedVertCoord() != PRES_VCOORD || CoupeMgrGetDimensionCoupe() != ZP) return;

  for (n=0; n < FldMgrGetNbChampsActifs() && code == VC_OK; n++)
    {
    FldMgrGetChamp(&champ, n);

    /* Les niveaux de pression s'affichent deja en pression. */
    if (champ->coupe.coupeValide != 1 || champ->coordonneeVerticale == PRESSION) continue;

    if (champ->coupe.pression == NULL)
      {
      champ->coupe.pression = (struct _PresCoupe *) calloc(1, sizeof(struct _PresCoupe));
      if (champ->coupe.pression == NULL)
        {
        code = VC_ERREUR_LECTURE;
        break;
        }
      champ->coupe.pression->code = Preparer(champ, champ->coupe.pression);
      if (champ->coupe.pression->code == VC_OK)
        {
        champ->coupe.niveauPresMin = champ->coupe.pression->presMin;
        champ->coupe.niveauPresMax = champ->coupe.pression->presMax;
        if (champ->coupe.pression->vc.grilleDifferente) avertir = 1;
        }
      }
    code = champ->coupe.pression->code;
    }

  if (code != VC_OK)
    {
    PcpForcerCoordNative();
    if (code == VC_PX_ABSENT)
      {
      snprintf(message, sizeof(message), VCoordMessage(code, lng), champ->coupe.pression->nbAbsents,
               champ->coupe.pression->nk, champ->nomvar);
      }
    else
      {
      snprintf(message, sizeof(message), "%s", VCoordMessage(code, lng));
      }
    MessageAvertissement(message, AVERTISSEMENT);
    }
  else if (avertir)
    {
    MessageAvertissement(VCoordMessage(VC_AVERT_GRILLE, lng), AVERTISSEMENT);
    }
}

/* Pressions le long de la coupe, dans l'ordre de coupe.niveauxCoupe :
   pres[k*niCoupe + i]. La pression a la surface est mise dans p0Coupe[niCoupe]
   s'il n'est pas NULL ; sans P0, c'est celle du niveau le plus bas. Le resultat doit etre libere par l'appelant ; NULL si la
   pression n'est pas disponible. */
float *CoupePresCalculer(_Champ *champ, float *p0Coupe)
{
  struct _PresCoupe *pc = champ->coupe.pression;
  int i, k, ni = champ->coupe.niCoupe, un = 1;
  float *p0, *p0ls, *pres;

  if (pc == NULL || pc->code != VC_OK) return NULL;

  p0 = (float *) malloc(2 * (size_t)ni * sizeof(float));
  pres = (float *) malloc((size_t)ni * pc->nk * sizeof(float));
  if (p0 == NULL || pres == NULL)
    {
    free(p0);
    free(pres);
    return NULL;
    }

  p0ls = p0 + ni;
  if (pc->p0 != NULL)
    {
    f77name(ez_rgdint_1_nw)(p0, champ->coupe.x, champ->coupe.y, &ni, pc->p0, &champ->dst.ni, &un, &champ->dst.nj);
    }
  if (pc->p0ls != NULL)
    {
    f77name(ez_rgdint_1_nw)(p0ls, champ->coupe.x, champ->coupe.y, &ni, pc->p0ls, &champ->dst.ni, &un, &champ->dst.nj);
    }

  if (pc->px != NULL)
    {
    for (k=0; k < pc->nk; k++)
      {
      f77name(ez_rgdint_1_nw)(&pres[(size_t)k*ni], champ->coupe.x, champ->coupe.y, &ni,
                              &pc->px[(size_t)k*champ->dst.ni*champ->dst.nj], &champ->dst.ni, &un, &champ->dst.nj);
      }
    if (pc->p0 == NULL)
      {
      for (i=0; i < ni; i++)
        {
        p0[i] = pres[i] > pres[(size_t)(pc->nk-1)*ni + i] ? pres[i] : pres[(size_t)(pc->nk-1)*ni + i];
        }
      }
    }
  else if (VCoordPressions(&pc->vc, ni, pc->nk, pc->ip1s, p0, pc->p0ls != NULL ? p0ls : NULL, pres) != VC_OK)
    {
    free(pres);
    pres = NULL;
    }

  if (pres != NULL && p0Coupe != NULL) memcpy(p0Coupe, p0, ni * sizeof(float));
  free(p0);
  return pres;
}
