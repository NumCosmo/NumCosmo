/***************************************************************************
 *            ncm_stamp.h
 *
 *  Thu Dec 31 14:06:45 2026
 *  Copyright  2026  Sandro Dias Pinto Vitenti
 *  <vitenti@uel.br>
 ****************************************************************************/
/*
 * ncm_stamp.h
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

#ifndef _NCM_STAMP_H_
#define _NCM_STAMP_H_

#include <glib.h>
#include <glib-object.h>
#include <numcosmo/build_cfg.h>

G_BEGIN_DECLS

#define NCM_TYPE_STAMP (ncm_stamp_get_type ())

G_DECLARE_FINAL_TYPE (NcmStamp, ncm_stamp, NCM, STAMP, GObject)

NcmStamp *ncm_stamp_new (void);
NcmStamp *ncm_stamp_ref (NcmStamp *stamp);
void ncm_stamp_free (NcmStamp *stamp);
void ncm_stamp_clear (NcmStamp **stamp);

gint64 ncm_stamp_get_time (NcmStamp *stamp);
const gchar *ncm_stamp_peek_id (NcmStamp *stamp);

gboolean ncm_stamp_equal (NcmStamp *a, NcmStamp *b);

gboolean ncm_stamp___eq__ (NcmStamp *stamp, GValue *other);
gboolean ncm_stamp___ne__ (NcmStamp *stamp, GValue *other);
guint ncm_stamp___hash__ (NcmStamp *stamp);

G_END_DECLS

#endif /* _NCM_STAMP_H_ */

