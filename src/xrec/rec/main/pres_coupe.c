/* Pression sur les niveaux des coupes et des profils verticaux.

   Tous les affichages en pression (profil, contours, couleurs, limites de
   l'axe) utilisent les valeurs calculees ici par vcoord.c, donc par vgrid. */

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
  float *p0, *p0ls;     /* hPa, sur la grille d'affichage ; p0ls peut etre NULL */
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
  free(pc);
  champ->coupe.pression = NULL;
}

/* Interpole les champs de reference a la grille d'affichage. Leur propre grille
   est utilisee : elle peut etre differente de celle du champ (UU, VV). */
static int InterpolerRef(_Champ *champ, struct _PresCoupe *pc)
{
  int code, cle, ni, nj, gdin, gdout, ancienGdin;
  size_t npts = (size_t)champ->dst.ni * champ->dst.nj;
  float *p0 = NULL, *p0ls = NULL;
  _Champ ref;

  code = VCoordLireRef(&pc->vc, champ->iun, champ->datev, champ->etiket, champ->ip2, champ->ip3, champ->typvar,
                       &p0, &p0ls, &ni, &nj, &cle);
  if (code != VC_OK) return code;

  memset(&ref, 0, sizeof(ref));
  ref.cle = cle;
  ref.iun = champ->iun;
  FldMgrGetFstPrm(&ref);

  pc->p0 = (float *) malloc(npts * sizeof(float));
  if (p0ls != NULL) pc->p0ls = (float *) malloc(npts * sizeof(float));
  ancienGdin = c_ezgetgdin();
  gdout = c_ezgetgdout();
  gdin = c_ezqkdef(ni, nj, ref.src.grtyp, ref.src.ig1, ref.src.ig2, ref.src.ig3, ref.src.ig4, champ->iun);

  if (pc->p0 == NULL || (p0ls != NULL && pc->p0ls == NULL) || gdin < 0)
    {
    code = VC_ERREUR_LECTURE;
    }
  else
    {
    c_ezdefset(gdout, gdin);
    c_ezsint(pc->p0, p0);
    if (p0ls != NULL) c_ezsint(pc->p0ls, p0ls);
    if (ancienGdin >= 0) c_ezdefset(gdout, ancienGdin);
    }

  free(p0);
  free(p0ls);
  return code;
}

static int Preparer(_Champ *champ, struct _PresCoupe *pc)
{
  int code, i, un = 1;
  int npts = champ->dst.ni * champ->dst.nj;
  float bidon, *sommet;
  _Champ niveau;

  code = VCoordLire(&pc->vc, champ->iun, champ->coordonneeVerticale, champ->src.grtyp[0], champ->src.ig1, champ->src.ig2);
  if (code != VC_OK) return code;

  code = InterpolerRef(champ, pc);
  if (code != VC_OK) return code;

  pc->nk = champ->coupe.nbNiveauxCoupe;
  pc->ip1s = (int *) malloc(pc->nk * sizeof(int));
  sommet = (float *) malloc((size_t)npts * sizeof(float));
  if (pc->ip1s == NULL || sommet == NULL)
    {
    free(sommet);
    return VC_ERREUR_LECTURE;
    }

  for (i=0; i < pc->nk; i++)
    {
    memset(&niveau, 0, sizeof(niveau));
    niveau.cle = champ->coupe.clesNiveaux[i];
    niveau.iun = champ->iun;
    FldMgrGetFstPrm(&niveau);
    pc->ip1s[i] = niveau.ip1;
    }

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

/* Prepare le calcul pour tous les champs de la coupe. S'il est impossible,
   avertit l'usager et revient a la coordonnee native. */
void CoupePresVerifier()
{
  int n, code = VC_OK, avertir = 0;
  int lng = c_getulng();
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
    MessageAvertissement(VCoordMessage(code, lng), AVERTISSEMENT);
    }
  else if (avertir)
    {
    MessageAvertissement(VCoordMessage(VC_AVERT_GRILLE, lng), AVERTISSEMENT);
    }
}

/* Pressions le long de la coupe, dans l'ordre de coupe.niveauxCoupe :
   pres[k*niCoupe + i]. La pression a la surface est mise dans p0Coupe[niCoupe]
   s'il n'est pas NULL. Le resultat doit etre libere par l'appelant ; NULL si la
   pression n'est pas disponible. */
float *CoupePresCalculer(_Champ *champ, float *p0Coupe)
{
  struct _PresCoupe *pc = champ->coupe.pression;
  int ni = champ->coupe.niCoupe, un = 1;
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
  f77name(ez_rgdint_1_nw)(p0, champ->coupe.x, champ->coupe.y, &ni, pc->p0, &champ->dst.ni, &un, &champ->dst.nj);
  if (pc->p0ls != NULL)
    {
    f77name(ez_rgdint_1_nw)(p0ls, champ->coupe.x, champ->coupe.y, &ni, pc->p0ls, &champ->dst.ni, &un, &champ->dst.nj);
    }

  if (VCoordPressions(&pc->vc, ni, pc->nk, pc->ip1s, p0, pc->p0ls != NULL ? p0ls : NULL, pres) != VC_OK)
    {
    free(pres);
    pres = NULL;
    }
  else if (p0Coupe != NULL)
    {
    memcpy(p0Coupe, p0, ni * sizeof(float));
    }
  free(p0);
  return pres;
}
