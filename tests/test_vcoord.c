/* Verifie vcoord.c avec les donnees de test de vgrid.

   test_vcoord <fichier> px <kind>
       Compare les pressions calculees au champ PX, produit par le modele.

   test_vcoord <fichier> partiel <kind> <code attendu> [nomvar a effacer ...]
       Efface des enregistrements d'une copie du fichier, comme si l'usager les
       avait oublies, et verifie que le calcul est refuse avec le bon code.
       Avec le code 0, le calcul doit reussir et concorder avec PX.

   <fichier> est relatif a $ECCI_DATA_DIR/vgrid/b_6.5/data. Retourne 77 (test
   saute) si les donnees ne sont pas disponibles. */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <unistd.h>
#include <rmn.h>
#include <rmn/convert_ip.h>
#include <vcoord.h>

#define SAUTE 77
#define MAX_CLES 1000
#define TOLERANCE 0.01   /* hPa */

typedef struct { int datev, ni, nj, ip1, ip2, ip3, ig1, ig2; char typvar[3], nomvar[5], etiket[13], grtyp[2]; } _Prm;

static void LirePrm(int cle, _Prm *p)
{
  int dateo, deet, npas, nk, nbits, datyp, ig3, ig4, swa, lng, dltf, ubc, ex1, ex2, ex3;
  double heures;

  strcpy(p->typvar, "  "); strcpy(p->nomvar, "    "); strcpy(p->etiket, "            "); strcpy(p->grtyp, " ");
  c_fstprm(cle, &dateo, &deet, &npas, &p->ni, &p->nj, &nk, &nbits, &datyp, &p->ip1, &p->ip2, &p->ip3,
           p->typvar, p->nomvar, p->etiket, p->grtyp, &p->ig1, &p->ig2, &ig3, &ig4,
           &swa, &lng, &dltf, &ubc, &ex1, &ex2, &ex3);
  heures = (double)deet * npas / 3600.0;
  f77name(incdatr)(&p->datev, &dateo, &heures);
}

static int Kind(int ip1)
{
  int kind, versNiveau = -1, faux = 0;
  float niveau;

  f77name(convip_plus)(&ip1, &niveau, &kind, &versNiveau, NULL, &faux, (F2Cl) 0);
  return kind;
}

static int Ip1(float niveau, int kind)
{
  int ip1, versIp1 = 2, faux = 0;

  f77name(convip_plus)(&ip1, &niveau, &kind, &versIp1, NULL, &faux, (F2Cl) 0);
  return ip1;
}

/* Cles des enregistrements "nomvar" dont l'ip1 est du type voulu */
static int Chercher(int iun, char *nomvar, int kind, int *cles)
{
  int ni, nj, nk, n, i, m = 0;
  _Prm p;

  if (c_fstinl(iun, &ni, &nj, &nk, -1, " ", -1, -1, -1, " ", nomvar, cles, &n, MAX_CLES) < 0) return 0;
  for (i=0; i < n; i++)
    {
    LirePrm(cles[i], &p);
    if (kind < 0 || Kind(p.ip1) == kind) cles[m++] = cles[i];
    }
  return m;
}

/* Meme suite d'appels que celle prevue pour une coupe */
static int Calculer(int iun, int *cles, int nk, int kind, float **pres, int *npts, _VCoord *vc)
{
  int code, k, ni, nj, ip1s[MAX_CLES];
  float *p0 = NULL, *p0ls = NULL;
  _Prm p;

  *pres = NULL;
  LirePrm(cles[0], &p);
  code = VCoordLire(vc, iun, kind, p.grtyp[0], p.ig1, p.ig2);
  if (code != VC_OK) return code;

  code = VCoordLireRef(vc, iun, p.datev, p.etiket, p.ip2, p.ip3, p.typvar, &p0, &p0ls, &ni, &nj);
  if (code != VC_OK) return code;

  for (k=0; k < nk; k++)
    {
    LirePrm(cles[k], &p);
    ip1s[k] = p.ip1;
    }
  *npts = ni * nj;
  *pres = (float *) malloc((size_t)*npts * nk * sizeof(float));
  code = VCoordPressions(vc, *npts, nk, ip1s, p0, p0ls, *pres);

  /* Un niveau etranger au descripteur doit etre refuse. */
  if (code == VC_OK)
    {
    int ip1Inconnu = Ip1(0.123456f, kind);
    float *bidon = (float *) malloc((size_t)*npts * sizeof(float));
    if (VCoordPressions(vc, *npts, 1, &ip1Inconnu, p0, p0ls, bidon) != VC_NIVEAU_INCONNU)
      {
      printf("ERREUR: niveau inconnu accepte\n");
      code = -1;
      }
    free(bidon);
    }
  free(p0);
  free(p0ls);
  return code;
}

static int TestPX(int iun, int kind)
{
  static char *vars[] = {"TT", "UU"};
  int v, k, i, nk, npts, ni, nj, nkpx, cle, code, cles[MAX_CLES], statut = 0;
  float *pres, *px;
  double err, errMax;
  _VCoord vc;
  _Prm p;

  for (v=0; v < 2; v++)
    {
    nk = Chercher(iun, vars[v], kind, cles);
    if (nk == 0) { printf("ERREUR: aucun niveau de %s\n", vars[v]); return 1; }
    code = Calculer(iun, cles, nk, kind, &pres, &npts, &vc);
    if (code != VC_OK) { printf("ERREUR %d: %s\n", code, VCoordMessage(code, 0)); return 1; }

    px = (float *) malloc((size_t)npts * sizeof(float));
    errMax = 0.0;
    for (k=0; k < nk; k++)
      {
      LirePrm(cles[k], &p);
      cle = c_fstinf(iun, &ni, &nj, &nkpx, -1, " ", p.ip1, -1, -1, " ", "PX");
      if (cle < 0 || ni*nj != npts || c_fstluk((void *)px, cle, &ni, &nj, &nkpx) < 0)
        {
        printf("ERREUR: PX absent pour ip1=%d\n", p.ip1);
        return 1;
        }
      for (i=0; i < npts; i++)
        {
        err = fabs((double)pres[(size_t)k*npts + i] - px[i]);
        if (!(err <= errMax)) errMax = err;
        }
      }
    printf("Vcode %d, %s: %d niveaux, ecart maximal avec PX: %.5f hPa\n", vc.vcode, vars[v], nk, errMax);
    if (!(errMax <= TOLERANCE)) statut = 1;
    free(px);
    free(pres);
    VCoordLiberer(&vc);
    }
  return statut;
}

int main(int argc, char **argv)
{
  char source[1024], copie[] = "/tmp/test_vcoord_XXXXXX", commande[2200];
  char *racine = getenv("ECCI_DATA_DIR");
  int iun = 0, i, j, n, fd, npts, code, attendu, statut, cles[MAX_CLES], kind;
  float *pres;
  _VCoord vc;

  if (argc < 4) { printf("Usage: voir le debut de test_vcoord.c\n"); return 1; }
  if (racine == NULL) { printf("ECCI_DATA_DIR n'est pas defini\n"); return SAUTE; }
  snprintf(source, sizeof(source), "%s/vgrid/b_6.5/data/%s", racine, argv[1]);
  if (access(source, R_OK) != 0) { printf("%s n'est pas disponible\n", source); return SAUTE; }
  kind = atoi(argv[3]);

  if (strcmp(argv[2], "px") == 0)
    {
    if (c_fnom(&iun, source, "RND+OLD+R/O", 0) < 0 || c_fstouv(iun, "RND") < 0) return 1;
    statut = TestPX(iun, kind);
    c_fstfrm(iun);
    c_fclos(iun);
    return statut;
    }

  if (argc < 5) return 1;
  attendu = atoi(argv[4]);
  fd = mkstemp(copie);
  if (fd < 0) return 1;
  close(fd);
  snprintf(commande, sizeof(commande), "cat '%s' > '%s'", source, copie);
  statut = 1;
  if (system(commande) == 0 && c_fnom(&iun, copie, "RND+OLD+R/W", 0) >= 0 && c_fstouv(iun, "RND") >= 0)
    {
    for (i=5; i < argc; i++)
      {
      n = Chercher(iun, argv[i], -1, cles);
      if (n == 0) printf("ERREUR: %s absent du fichier d'origine\n", argv[i]);
      for (j=0; j < n; j++) c_fsteff(cles[j]);
      if (n == 0 || Chercher(iun, argv[i], -1, cles) != 0) goto fin;
      }
    n = Chercher(iun, "TT", kind, cles);
    if (attendu == VC_OK)
      {
      statut = TestPX(iun, kind);
      }
    else if (n > 0)
      {
      code = Calculer(iun, cles, n, kind, &pres, &npts, &vc);
      printf("Code %d (attendu %d)\n%s\n", code, attendu, VCoordMessage(code, 0));
      statut = (code == attendu) ? 0 : 1;
      free(pres);
      VCoordLiberer(&vc);
      }
fin:
    c_fstfrm(iun);
    c_fclos(iun);
    }
  unlink(copie);
  return statut;
}
