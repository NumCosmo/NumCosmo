/***************************************************************************
 *            ncm_model_private.h
 *
 *  Mon November 30 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * ncm_model_private.h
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

#ifndef _NCM_MODEL_PRIVATE_H_
#define _NCM_MODEL_PRIVATE_H_

#include <glib.h>
#include "ncm/model/ncm_model.h"

G_BEGIN_DECLS

/*
 * A batch of parameter writes on the host of @model and its submodels, where a model
 * without a host is its own. Between _ncm_model_batch_begin() and the matching
 * _ncm_model_batch_end(), ncm_model_params_update() and ncm_model_orig_params_update()
 * on a model of that host record the write and convert nothing. The last
 * _ncm_model_batch_end() updates the host and its submodels in one pass, see
 * ncm_model_params_update(). Batches on the same host nest. No parameter of these
 * models may be read inside a batch.
 */
void _ncm_model_batch_begin (NcmModel *model);
void _ncm_model_batch_end (NcmModel *model);

/*
 * Aborts unless the construction of @model ended with the dispatch that sets the
 * reparametrizations kept by its submodels (NcmModel:reparam): GObject must hold
 * notifications until the end of g_object_new() and dispatch them then.
 */
void _ncm_model_check_ready (NcmModel *model);

G_END_DECLS

#endif /* _NCM_MODEL_PRIVATE_H_ */

