/***************************************************************************
 *            test_ncm_lapack.c
 *
 *  Thu September 25 12:00:00 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * test_ncm_lapack.c
 * Copyright (C) 2026 Sandro Dias Pinto Vitenti <vitenti@uel.br>
 *
 * numcosmo is free software: you can redistribute it and/or modify it
 * under the terms of the GNU General Public License as published by the
 * Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * numcosmo is distributed in the hope that it will be useful, but
 * WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
 * See the GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License along
 * with this program.  If not, see <http://www.gnu.org/licenses/>.
 */

#ifdef HAVE_CONFIG_H
#  include "config.h"
#undef GSL_RANGE_CHECK_OFF
#endif /* HAVE_CONFIG_H */
#include <numcosmo/numcosmo.h>

#include <math.h>
#include <glib.h>
#include <glib-object.h>
#include <string.h>

static void test_ncm_lapack_dsyevd (void);
static void test_ncm_lapack_dgeev (void);
static void test_ncm_lapack_dgesv (void);
static void test_ncm_lapack_dgbtrf_dgbtrs (void);
static void test_ncm_lapack_dsytrf_dsytrs (void);
static void test_ncm_lapack_dptsv (void);
static void test_ncm_lapack_dgeqrf (void);
static void test_ncm_lapack_dgels (void);
static void test_ncm_lapack_dgesdd (void);
static void test_ncm_lapack_ws (void);

/* A symmetric positive definite 3x3 matrix, row-major */
static const gdouble A_spd[9] = {4.0, 1.0, 0.5, 1.0, 3.0, 0.2, 0.5, 0.2, 2.0};

/* A general 3x3 matrix, row-major */
static const gdouble A_gen[9] = {2.0, 1.0, 0.0, -1.0, 3.0, 1.0, 0.5, 0.0, 1.0};

gint
main (gint argc, gchar *argv[])
{
  g_test_init (&argc, &argv, NULL);
  ncm_cfg_init_full_ptr (&argc, &argv);
  ncm_cfg_enable_gsl_err_handler ();

  g_test_set_nonfatal_assertions ();

  g_test_add_func ("/ncm/lapack/ws", &test_ncm_lapack_ws);
#ifdef HAVE_LAPACK
  g_test_add_func ("/ncm/lapack/dsyevd", &test_ncm_lapack_dsyevd);
  g_test_add_func ("/ncm/lapack/dgeev", &test_ncm_lapack_dgeev);
  g_test_add_func ("/ncm/lapack/dgesv", &test_ncm_lapack_dgesv);
#if defined (HAVE_DGBTRF_) && defined (HAVE_DGBTRS_)
  g_test_add_func ("/ncm/lapack/dgbtrf_dgbtrs", &test_ncm_lapack_dgbtrf_dgbtrs);
#endif /* defined (HAVE_DGBTRF_) && defined (HAVE_DGBTRS_) */
  g_test_add_func ("/ncm/lapack/dsytrf_dsytrs", &test_ncm_lapack_dsytrf_dsytrs);
  g_test_add_func ("/ncm/lapack/dptsv", &test_ncm_lapack_dptsv);
  g_test_add_func ("/ncm/lapack/dgeqrf", &test_ncm_lapack_dgeqrf);
  g_test_add_func ("/ncm/lapack/dgels", &test_ncm_lapack_dgels);
  g_test_add_func ("/ncm/lapack/dgesdd", &test_ncm_lapack_dgesdd);
#endif /* HAVE_LAPACK */

  g_test_run ();
}

static void
_test_lapack_matvec (const gdouble *A, const gdouble *x, gdouble *y, gboolean trans)
{
  guint i, j;

  for (i = 0; i < 3; i++)
  {
    y[i] = 0.0;

    for (j = 0; j < 3; j++)
      y[i] += (trans ? A[j * 3 + i] : A[i * 3 + j]) * x[j];
  }
}

static void
test_ncm_lapack_dsyevd (void)
{
  NcmLapackWS *ws = ncm_lapack_ws_new ();
  gdouble a[9], w[3];
  guint k;

  memcpy (a, A_spd, sizeof (a));
  g_assert_cmpint (ncm_lapack_dsyevd ('V', 'U', 3, a, 3, w, ws), ==, 0);

  g_assert_cmpfloat (w[0], <=, w[1]);
  g_assert_cmpfloat (w[1], <=, w[2]);

  /* The eigenvectors are the rows of a */
  for (k = 0; k < 3; k++)
  {
    gdouble Av[3];
    guint i;

    _test_lapack_matvec (A_spd, &a[k * 3], Av, FALSE);

    for (i = 0; i < 3; i++)
      ncm_assert_cmpdouble_e (Av[i], ==, w[k] * a[k * 3 + i], 1.0e-13, 1.0e-14);
  }

  ncm_lapack_ws_free (ws);
}

static void
test_ncm_lapack_dgeev (void)
{
  gdouble a[9], wr[3], wi[3], vl[9], vr[9], work[64];
  guint k;

  memcpy (a, A_gen, sizeof (a));
  g_assert_cmpint (ncm_lapack_dgeev ('V', 'V', 3, a, 3, wr, wi, vl, 3, vr, 3, work, 64), ==, 0);

  /* For the real eigenvalues, the rows of vr are right eigenvectors of the row-major matrix */
  for (k = 0; k < 3; k++)
  {
    gdouble Av[3];
    guint i;

    if (wi[k] != 0.0)
      continue;

    _test_lapack_matvec (A_gen, &vr[k * 3], Av, FALSE);

    for (i = 0; i < 3; i++)
      ncm_assert_cmpdouble_e (Av[i], ==, wr[k] * vr[k * 3 + i], 1.0e-12, 1.0e-13);
  }
}

static void
test_ncm_lapack_dgesv (void)
{
  const gdouble b0[3] = {1.0, -2.0, 0.5};
  gdouble a[9], b[3], Ax[3];
  gint ipiv[3];
  guint i;

  /* The array is read in column-major order: given row-major A it solves A^T x = b */
  memcpy (a, A_gen, sizeof (a));
  memcpy (b, b0, sizeof (b));
  g_assert_cmpint (ncm_lapack_dgesv (3, 1, a, 3, ipiv, b, 3), ==, 0);

  _test_lapack_matvec (A_gen, b, Ax, TRUE);

  for (i = 0; i < 3; i++)
    ncm_assert_cmpdouble_e (Ax[i], ==, b0[i], 1.0e-14, 1.0e-15);
}

/*
 * A 5 x 5 band matrix with kl = 1 and ku = 2 whose first pivot is zero, so the
 * factorization must swap rows. Solves A x = b ('N') and A^T x = b ('T') and checks the
 * residuals against the dense matrix.
 */
static void
test_ncm_lapack_dgbtrf_dgbtrs (void)
{
  const gint n          = 5;
  const gint kl         = 1;
  const gint ku         = 2;
  const gint ldab       = 2 * kl + ku + 1;
  const gdouble A[5][5] = {
    {0.0, 2.0, 1.0, 0.0, 0.0},
    {3.0, 1.0, -1.0, 0.5, 0.0},
    {0.0, 4.0, 2.0, 1.0, -2.0},
    {0.0, 0.0, 1.0, 5.0, 1.0},
    {0.0, 0.0, 0.0, -1.0, 3.0},
  };
  const gdouble b0[5] = {1.0, -2.0, 0.5, 3.0, -1.0};
  const gchar trans[] = {'N', 'T'};
  guint tr;

  for (tr = 0; tr < 2; tr++)
  {
    gdouble ab[5 * 6] = {0.0};
    gdouble b[5];
    gint ipiv[5];
    gint i, j;

    /* Column-major band storage: A(i, j) is ab[j * ldab + kl + ku + i - j] */
    for (j = 0; j < n; j++)
      for (i = MAX (0, j - ku); i <= MIN (n - 1, j + kl); i++)
        ab[j * ldab + kl + ku + i - j] = A[i][j];

    memcpy (b, b0, sizeof (b));
    g_assert_cmpint (ncm_lapack_dgbtrf (n, n, kl, ku, ab, ldab, ipiv), ==, 0);
    g_assert_cmpint (ipiv[0], ==, 2);
    g_assert_cmpint (ncm_lapack_dgbtrs (trans[tr], n, kl, ku, 1, ab, ldab, ipiv, b, n), ==, 0);

    for (i = 0; i < n; i++)
    {
      gdouble Ax = 0.0;

      for (j = 0; j < n; j++)
        Ax += ((tr == 0) ? A[i][j] : A[j][i]) * b[j];

      ncm_assert_cmpdouble_e (Ax, ==, b0[i], 1.0e-14, 1.0e-15);
    }
  }
}

static void
test_ncm_lapack_dsytrf_dsytrs (void)
{
  NcmLapackWS *ws     = ncm_lapack_ws_new ();
  const gdouble b0[3] = {1.0, -2.0, 0.5};
  gdouble a[9], b[3], Ax[3];
  gint ipiv[3];
  guint i;

  memcpy (a, A_spd, sizeof (a));
  memcpy (b, b0, sizeof (b));
  g_assert_cmpint (ncm_lapack_dsytrf ('U', 3, a, 3, ipiv, ws), ==, 0);
  g_assert_cmpint (ncm_lapack_dsytrs ('U', 3, 1, a, 3, ipiv, b, 3), ==, 0);

  _test_lapack_matvec (A_spd, b, Ax, FALSE);

  for (i = 0; i < 3; i++)
    ncm_assert_cmpdouble_e (Ax[i], ==, b0[i], 1.0e-14, 1.0e-15);

  ncm_lapack_ws_free (ws);
}

static void
test_ncm_lapack_dptsv (void)
{
  /* Tridiagonal: diagonal 4, off-diagonal 1 */
  gdouble d[4]        = {4.0, 4.0, 4.0, 4.0};
  gdouble e[3]        = {1.0, 1.0, 1.0};
  const gdouble b0[4] = {1.0, 2.0, 3.0, 4.0};
  gdouble b[4], x[4];
  guint i;

  memcpy (b, b0, sizeof (b));
  g_assert_cmpint (ncm_lapack_dptsv (d, e, b, x, 4), ==, 0);

  for (i = 0; i < 4; i++)
  {
    const gdouble Ax = 4.0 * x[i] + ((i > 0) ? x[i - 1] : 0.0) + ((i < 3) ? x[i + 1] : 0.0);

    ncm_assert_cmpdouble_e (Ax, ==, b0[i], 1.0e-14, 1.0e-15);
  }
}

static void
test_ncm_lapack_dgeqrf (void)
{
  NcmLapackWS *ws = ncm_lapack_ws_new ();
  gdouble a[9], tau[3];
  guint i, j, k;

  /* QR of the row-major matrix: R is the upper triangle and A^T A = R^T R */
  memcpy (a, A_gen, sizeof (a));
  g_assert_cmpint (ncm_lapack_dgeqrf (3, 3, a, 3, tau, ws), ==, 0);

  for (i = 0; i < 3; i++)
  {
    for (j = 0; j < 3; j++)
    {
      gdouble AtA = 0.0, RtR = 0.0;

      for (k = 0; k < 3; k++)
      {
        AtA += A_gen[k * 3 + i] * A_gen[k * 3 + j];

        if ((k <= i) && (k <= j))
          RtR += a[k * 3 + i] * a[k * 3 + j];
      }

      ncm_assert_cmpdouble_e (RtR, ==, AtA, 1.0e-13, 1.0e-14);
    }
  }

  ncm_lapack_ws_free (ws);
}

static void
test_ncm_lapack_dgels (void)
{
  /* Least squares fit of y = c0 + c1 t to four points, row-major 4x2 design matrix */
  const gdouble t[4] = {0.0, 1.0, 2.0, 3.0};
  const gdouble y[4] = {1.0, 2.9, 5.1, 7.0};
  gdouble a[8], b[4], work[64];
  gdouble S0 = 0.0, S1 = 0.0, S2 = 0.0, Y0 = 0.0, Y1 = 0.0;
  guint i;

  for (i = 0; i < 4; i++)
  {
    a[i * 2 + 0] = 1.0;
    a[i * 2 + 1] = t[i];
    b[i]         = y[i];
    S0          += 1.0;
    S1          += t[i];
    S2          += t[i] * t[i];
    Y0          += y[i];
    Y1          += t[i] * y[i];
  }

  g_assert_cmpint (ncm_lapack_dgels ('N', 4, 2, 1, a, 2, b, 4, work, 64), ==, 0);

  /* Normal equations */
  {
    const gdouble det = S0 * S2 - S1 * S1;
    const gdouble c0  = (S2 * Y0 - S1 * Y1) / det;
    const gdouble c1  = (S0 * Y1 - S1 * Y0) / det;

    ncm_assert_cmpdouble_e (b[0], ==, c0, 1.0e-13, 0.0);
    ncm_assert_cmpdouble_e (b[1], ==, c1, 1.0e-13, 0.0);
  }
}

/*
 * The 3 x 4 column-major matrix A = 3 e_0 f_1^T + 2 e_2 f_3^T + 0.5 e_1 (f_0 + f_2)^T / sqrt 2
 * has the singular values 3, 2 and 0.5; DGESDD with 'S' returns them in decreasing order,
 * orthonormal U and V, and U Sigma V^T equals A. The workspace is reused for a second call.
 */
static void
test_ncm_lapack_dgesdd (void)
{
  const gint m    = 3;
  const gint n    = 4;
  const gdouble h = 0.5 / sqrt (2.0);
  NcmLapackWS *ws = ncm_lapack_ws_new ();
  gdouble a0[12]  = {0.0};
  gdouble a[12], s[3], u[9], vt[12];
  guint rep, i, j, k;

  a0[0 + m * 1] = 3.0;
  a0[2 + m * 3] = 2.0;
  a0[1 + m * 0] = h;
  a0[1 + m * 2] = h;

  for (rep = 0; rep < 2; rep++)
  {
    memcpy (a, a0, sizeof (a));
    g_assert_cmpint (ncm_lapack_dgesdd ('S', m, n, a, m, s, u, m, vt, m, ws), ==, 0);

    ncm_assert_cmpdouble_e (s[0], ==, 3.0, 1.0e-14, 0.0);
    ncm_assert_cmpdouble_e (s[1], ==, 2.0, 1.0e-14, 0.0);
    ncm_assert_cmpdouble_e (s[2], ==, 0.5, 1.0e-14, 0.0);

    for (i = 0; i < 3; i++)
    {
      for (j = 0; j < 3; j++)
      {
        gdouble uu = 0.0;
        gdouble vv = 0.0;

        for (k = 0; k < 3; k++)
          uu += u[k + m * i] * u[k + m * j];

        for (k = 0; k < 4; k++)
          vv += vt[i + m * k] * vt[j + m * k];

        ncm_assert_cmpdouble_e (uu, ==, (i == j) ? 1.0 : 0.0, 1.0e-14, 1.0e-14);
        ncm_assert_cmpdouble_e (vv, ==, (i == j) ? 1.0 : 0.0, 1.0e-14, 1.0e-14);
      }
    }

    for (i = 0; i < 3; i++)
    {
      for (j = 0; j < 4; j++)
      {
        gdouble usv = 0.0;

        for (k = 0; k < 3; k++)
          usv += u[i + m * k] * s[k] * vt[k + m * j];

        ncm_assert_cmpdouble_e (usv, ==, a0[i + m * j], 1.0e-14, 1.0e-14);
      }
    }
  }

  ncm_lapack_ws_free (ws);
}

static void
test_ncm_lapack_ws (void)
{
  NcmLapackWS *ws  = ncm_lapack_ws_new ();
  NcmLapackWS *ws2 = ncm_lapack_ws_dup (ws);

  ncm_lapack_ws_free (ws);
  ncm_lapack_ws_clear (&ws2);
  g_assert_null (ws2);
}

