/***************************************************************************
 *            ncm_spline_func_private.h
 *
 *  Tue Dec 08 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * ncm_spline_func_private.h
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

#ifndef _NCM_SPLINE_FUNC_PRIVATE_H_
#define _NCM_SPLINE_FUNC_PRIVATE_H_

#include <glib.h>

G_BEGIN_DECLS

/*
 * Number of knots the adaptive placement starts from: NcmSplineFunc for
 * #NcmSplineCubicNotaknot, and ncm_function_sample_set_adaptive_midpoint_full() for every
 * spline. It is independent of ncm_spline_min_size(); the knots these placements produce
 * depend on it.
 */
#define NCM_SPLINE_FUNC_START_KNOTS 6

G_END_DECLS

#endif /* _NCM_SPLINE_FUNC_PRIVATE_H_ */

