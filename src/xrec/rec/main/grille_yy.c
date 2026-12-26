/* Prise en charge des grilles Yin-Yang (grtyp 'U') dans xrec.
 *
 * Un champ Yin-Yang peut etre affiche de quatre facons :
 *   VUE_PLANETE   grille lat-lon globale, au pas du modele (par defaut)
 *   VUE_YIN_YANG  les deux panneaux aux points du modele, Yin en bas, Yang en haut
 *   VUE_YIN       le panneau Yin seul, aux points du modele
 *   VUE_YANG      le panneau Yang seul, aux points du modele
 *
 * Toutes les interpolations passent par ezscint.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <rmn/rpnmacros.h>
#include <rmn/ezscint.h>
#include <wgl.h>
#include <rec.h>
#include <rec_functions.h>
#include <gmp.h>
#include "grille_yy.h"

extern GeoMapInfoStruct mapInfo;
extern _Viewport viewp;
extern _XContour xc;

#define NB_MAX_SOUS_GRILLES 64

/* Les sous-grilles n'existent qu'en memoire : leurs axes ne sont pas dans le
   fichier, et c_ezqkdef ne peut donc pas les retrouver. */
typedef struct
{
  int gdid, ni, nj, ig1, ig2, ig3, ig4;
} _SousGrille;

static _SousGrille sousGrilles[NB_MAX_SOUS_GRILLES];
static int nbSousGrilles = 0;

static int vueYY = VUE_PLANETE;
static int contourYin = 0;

/* ---------------------------------------------------------------------- */

int YYGetVue(void)          { return vueYY; }
void YYSetVue(int vue)      { vueYY = vue; }
int YYGetContourYin(void)   { return contourYin; }
void YYSetContourYin(int c) { contourYin = c; }

/* ---------------------------------------------------------------------- */

int YYEstYinYang(int gdid)
{
  return gdid >= 0 && c_ezget_nsubgrids(gdid) == 2;
}

/* ---------------------------------------------------------------------- */

/* Donne les identificateurs de Yin et de Yang; retourne 0 si gdid n'est pas une grille YY */

static int SousGrilles(int gdid, int ids[2])
{
  int i, n;
  char grtyp[2] = " ", grref[2] = " ";
  int ref1, ref2, ref3, ref4;
  _SousGrille sg;

  if (!YYEstYinYang(gdid)) return 0;
  c_ezget_subgridids(gdid, ids);

  for (i=0; i < 2; i++)
    {
    for (n=0; n < nbSousGrilles; n++)
      if (sousGrilles[n].gdid == ids[i]) break;

    if (n == nbSousGrilles && nbSousGrilles < NB_MAX_SOUS_GRILLES)
      {
      sg.gdid = ids[i];
      c_ezgxprm(ids[i], &sg.ni, &sg.nj, grtyp, &sg.ig1, &sg.ig2, &sg.ig3, &sg.ig4,
                grref, &ref1, &ref2, &ref3, &ref4);
      sousGrilles[nbSousGrilles++] = sg;
      }
    }
  return 1;
}

/* ---------------------------------------------------------------------- */

/* Retrouve une sous-grille d'apres ses parametres, ou retourne -1.
   Deux grilles YY de meme taille et de meme rotation, mais d'axes differents,
   ont des sous-grilles de memes parametres : la grille courante a priorite. */

int YYTrouverSousGrille(char grtyp, int ni, int nj, int ig1, int ig2, int ig3, int ig4)
{
  int n, gdout, trouve = -1;

  if (grtyp != 'Z' || nbSousGrilles == 0) return -1;

  gdout = c_ezgetgdout();
  for (n=0; n < nbSousGrilles; n++)
    {
    _SousGrille *sg = &sousGrilles[n];
    if (sg->ni == ni && sg->nj == nj && sg->ig1 == ig1 && sg->ig2 == ig2 &&
        sg->ig3 == ig3 && sg->ig4 == ig4)
      {
      if (sg->gdid == gdout) return gdout;
      trouve = sg->gdid;
      }
    }
  return trouve;
}

/* ---------------------------------------------------------------------- */

int YYEstSousGrille(int gdid)
{
  int n;

  for (n=0; n < nbSousGrilles; n++)
    if (sousGrilles[n].gdid == gdid) return 1;
  return 0;
}

/* ---------------------------------------------------------------------- */

/* Grille lat-lon globale dont le pas ne depasse pas celui du modele */

static int GrillePlanete(int yin)
{
  char grtyp[2] = " ", grref[2] = " ";
  int ni, nj, ig1, ig2, ig3, ig4, ref1, ref2, ref3, ref4, i;
  float *ax, *ay, pasx, pasy;

  c_ezgxprm(yin, &ni, &nj, grtyp, &ig1, &ig2, &ig3, &ig4, grref, &ref1, &ref2, &ref3, &ref4);
  ax = (float *) malloc(ni*sizeof(float));
  ay = (float *) malloc(nj*sizeof(float));
  c_gdgaxes(yin, ax, ay);

  pasx = 360.0;
  for (i=1; i < ni; i++) pasx = fminf(pasx, ax[i] - ax[i-1]);
  pasy = 180.0;
  for (i=1; i < nj; i++) pasy = fminf(pasy, ay[i] - ay[i-1]);
  free(ax);
  free(ay);

  if (pasx <= 0.0 || pasy <= 0.0)
    {
    ni = 361;
    nj = 181;
    }
  else
    {
    /* La tolerance evite d'ajouter un point pour une erreur d'arrondi des axes */
    ni = (int) ceil(360.0/pasx - 0.01) + 1;
    nj = (int) ceil(180.0/pasy - 0.01) + 1;
    }
  return c_ezqkdef(ni, nj, "B", 0, 0, 0, 0, 0);
}

/* ---------------------------------------------------------------------- */

/* Grille d'affichage d'un champ de grille gdin, selon la vue choisie */

int YYGrilleDeVue(int gdin)
{
  int ids[2];

  if (!SousGrilles(gdin, ids)) return gdin;

  switch (vueYY)
    {
    case VUE_YIN_YANG:
      return gdin;

    case VUE_YIN:
      return ids[0];

    case VUE_YANG:
      return ids[1];

    default:
      return GrillePlanete(ids[0]);
    }
}

/* ---------------------------------------------------------------------- */

/* Vrai si les deux panneaux sont affiches l'un au-dessus de l'autre */

int YYDeuxPanneaux(void)
{
  return mapInfo.type == 'U';
}

/* ---------------------------------------------------------------------- */

/* Rangees [j1,j2] du panneau qui contient y. Pour toute autre grille : [1,nj] */

void YYRangeesPanneau(char grtyp, int nj, float y, int *j1, int *j2)
{
  *j1 = 1;
  *j2 = nj;
  if (grtyp != 'U') return;

  if (y < 0.5 * (nj + 1))
    *j2 = nj / 2;
  else
    *j1 = nj / 2 + 1;
}

/* ---------------------------------------------------------------------- */

/* Quand les deux panneaux sont affiches, une ligne de coupe ou de serie
   s'arrete au bord du panneau ou elle commence : les rangees voisines de part
   et d'autre de la separation ne le sont pas sur la Terre. */

void YYBornerLigne(float *x1, float *y1, float *x2, float *y2)
{
  int j1, j2;
  float bord;

  if (!YYDeuxPanneaux()) return;

  YYRangeesPanneau('U', mapInfo.nj, *y1, &j1, &j2);

  /* Un depart dans l'espace entre les panneaux est ramene au bord le plus proche */
  if (j1 == 1 && *y1 > (float) j2) *y1 = (float) j2;
  if (j1 > 1  && *y1 < (float) j1) *y1 = (float) j1;

  if (j1 == 1 && *y2 > (float) j2)
    bord = (float) j2;
  else if (j1 > 1 && *y2 < (float) j1)
    bord = (float) j1;
  else
    return;

  *x2 = *x1 + (*x2 - *x1) * (bord - *y1) / (*y2 - *y1);
  *y2 = bord;
}

/* ---------------------------------------------------------------------- */

static void AjouterPoint(ListePointsStruct *item, float x, float y, int pen)
{
  int n = item->npts;

  item->pointsGeo[n].x = x;
  item->pointsGeo[n].y = y;
  item->pen[n] = (char) pen;
  if (n == 0)
    {
    item->xmin = item->xmax = x;
    item->ymin = item->ymax = y;
    }
  else
    {
    if (x < item->xmin) item->xmin = x;
    if (x > item->xmax) item->xmax = x;
    if (y < item->ymin) item->ymin = y;
    if (y > item->ymax) item->ymax = y;
    }
  item->npts++;
}

/* Portion [t0,t1] du segment qui se trouve dans le panneau [1,ni]x[1,nj] */

static int CouperSegment(float xa, float ya, float xb, float yb, int ni, int nj, float *t0, float *t1)
{
  float p[4], q[4], t;
  int k;

  p[0] = xa - xb;  q[0] = xa - 1.0;
  p[1] = xb - xa;  q[1] = (float) ni - xa;
  p[2] = ya - yb;  q[2] = ya - 1.0;
  p[3] = yb - ya;  q[3] = (float) nj - ya;
  *t0 = 0.0;
  *t1 = 1.0;
  for (k=0; k < 4; k++)
    {
    if (p[k] == 0.0)
      {
      if (q[k] < 0.0) return 0;
      }
    else
      {
      t = q[k] / p[k];
      if (p[k] < 0.0)
        { if (t > *t0) *t0 = t; }
      else
        { if (t < *t1) *t1 = t; }
      }
    }
  return *t0 < *t1;
}

/* Convertit une ligne geographique en x-y des deux panneaux. La plume est levee
   hors de chaque panneau, de sorte que les deux tiennent dans un seul item. */

void YYConvertirLigne(int gdid, ListePointsStruct *item, float *lats, float *lons, int npts)
{
  int ids[2], ni, nj, k, n, max, leve;
  char grtyp[2] = " ";
  int ig1, ig2, ig3, ig4;
  float *x, *y, t0, t1, dx, dy, decal;

  max = 4*npts + 1;
  item->npts = 0;
  item->statutPRGrille = 1;
  item->full_line = 0;
  item->xmin = item->xmax = item->ymin = item->ymax = 0.0;
  item->pointsGeo = (PointGeoStruct *) calloc(max, sizeof(PointGeoStruct));
  item->pen = (char *) calloc(max, sizeof(char));

  if (!SousGrilles(gdid, ids)) return;

  x = (float *) malloc(npts*sizeof(float));
  y = (float *) malloc(npts*sizeof(float));
  for (k=0; k < 2; k++)
    {
    c_ezgprm(ids[k], grtyp, &ni, &nj, &ig1, &ig2, &ig3, &ig4);
    c_gdxyfll(ids[k], x, y, lats, lons, npts);
    decal = (float) (k*nj);
    leve = 1;
    for (n=1; n < npts; n++)
      {
      dx = x[n] - x[n-1];
      dy = y[n] - y[n-1];
      /* Saut de longitude (derriere le panneau), ou segment hors du panneau */
      if (fabs(dx) > 0.5*ni || !CouperSegment(x[n-1], y[n-1], x[n], y[n], ni, nj, &t0, &t1))
        {
        leve = 1;
        continue;
        }
      if (leve || t0 > 0.0)
        AjouterPoint(item, x[n-1] + t0*dx, y[n-1] + t0*dy + decal, 0);
      AjouterPoint(item, x[n-1] + t1*dx, y[n-1] + t1*dy + decal, 1);
      leve = (t1 < 1.0);
      }
    }
  free(x);
  free(y);
}

/* ---------------------------------------------------------------------- */

static void Rectangle(float x1, float y1, float x2, float y2)
{
  c_wglmvx(x1, y1);
  c_wgldrx(x2, y1);
  c_wgldrx(x2, y2);
  c_wgldrx(x1, y2);
  c_wgldrx(x1, y1);
}

/* Efface l'interpolation, sans signification, entre la derniere rangee de Yin
   et la premiere de Yang, puis encadre les deux panneaux */

static void DessinerPanneaux(void)
{
  int i1, j1, i2, j2, nj2;
  float ni, nj;

  nj2 = mapInfo.nj / 2;
  ni = (float) mapInfo.ni;
  nj = (float) mapInfo.nj;

  c_wglxai(&i1, &j1, 1.0, (float) nj2);
  c_wglxai(&i2, &j2, ni, (float) (nj2 + 1));
  if (j1 < viewp.vj1) j1 = viewp.vj1;
  if (j2 > viewp.vj2) j2 = viewp.vj2;
  if (j1 < j2)
    {
    c_wglcol(xc.attributs[FOND].indCouleurFore);
    c_wglrfi(viewp.vi1, j1, viewp.vi2, j2);
    }

  c_wglcol(NOIR);
  c_wgllwi(1);
  c_wglsld(0);
  Rectangle(1.0, 1.0, ni, (float) nj2);
  Rectangle(1.0, (float) (nj2 + 1), ni, nj);
}

/* Trace le bord de la grille Yin de gdin sur la grille affichee */

static void DessinerContourYin(int gdin, int gdout)
{
  int ids[2], ni, nj, ig1, ig2, ig3, ig4, n, np, c, passe;
  char grtyp[2] = " ";
  float *x, *y, *lat, *lon, t, rx, ry;

  if (!SousGrilles(gdin, ids)) return;
  if (gdout == ids[1]) return;    /* Yang n'est qu'effleure par le bord de Yin */
  c_ezgprm(ids[0], grtyp, &ni, &nj, &ig1, &ig2, &ig3, &ig4);

  np = 4*360 + 1;
  x   = (float *) malloc(np*sizeof(float));
  y   = (float *) malloc(np*sizeof(float));
  lat = (float *) malloc(np*sizeof(float));
  lon = (float *) malloc(np*sizeof(float));
  for (n=0; n < np; n++)
    {
    c = (n / 360) % 4;
    t = (float) (n % 360) / 360.0;
    x[n] = (c == 0) ? 1.0 + t*(ni-1) : (c == 1) ? ni : (c == 2) ? ni - t*(ni-1) : 1.0;
    y[n] = (c == 0) ? 1.0 : (c == 1) ? 1.0 + t*(nj-1) : (c == 2) ? nj : nj - t*(nj-1);
    }

  /* L'ecran donne deja le bord si le panneau y est; sinon, passer par lat-lon */
  if (gdout != ids[0] && gdout != gdin)
    {
    c_gdllfxy(ids[0], lat, lon, x, y, np);
    c_gdxyfll(gdout, x, y, lat, lon, np);
    }

  /* Rouge sur un lisere blanc, pour rester visible sur toutes les couleurs */
  c_wglsld(0);
  for (passe=0; passe < 2; passe++)
    {
    c_wglcol(passe == 0 ? BLANC : ROUGE);
    c_wgllwi(passe == 0 ? 4 : 2);
    for (n=0; n < np; n++)
      {
      c_xy2fxfy(&rx, &ry, x[n], y[n]);
      if (n == 0 || fabs(x[n] - x[n-1]) > 0.5*mapInfo.ni)
        c_wglmvx(rx, ry);
      else
        c_wgldrx(rx, ry);
      }
    }

  c_wgllwi(1);
  free(x);
  free(y);
  free(lat);
  free(lon);
}

/* Elements propres aux grilles YY, traces par-dessus le champ indChamp */

void YYDessiner(int indChamp)
{
  int i;
  _Champ *champ;

  if (YYDeuxPanneaux()) DessinerPanneaux();

  if (!contourYin || indChamp != FldMgrGetNbChampsActifs() - 1) return;

  for (i=0; i <= indChamp; i++)
    {
    FldMgrGetChamp(&champ, i);
    if (champ->src.grtyp[0] == 'U')
      {
      DessinerContourYin(c_ezgdefrec(champ->src.ni, champ->src.nj, champ->src.grtyp,
                                     champ->src.ig1, champ->src.ig2, champ->src.ig3, champ->src.ig4),
                         c_ezgetgdout());
      return;
      }
    }
}
