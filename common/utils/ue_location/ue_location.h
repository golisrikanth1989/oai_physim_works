/*
 * SPDX-License-Identifier: LicenseRef-CSSL-1.0
 */

#ifndef __UE_LOCATION__H__
#define __UE_LOCATION__H__

#include "ue_location_types.h"

// read the position of each UE instance from the config file ("position<Mod_id>" sections)
// must be called once at startup, after the config module is loaded and before any call to get_position_coordinates()
void ue_location_init(int num_ue);

// replace the position of a UE instance at runtime (e.g. from telnet), safe to call from any thread
void ue_location_set_position(int Mod_id, const position_t *position);

// safe to call from real-time threads; the lock is only held for a copy of the position
void get_position_coordinates(int Mod_id, position_t *position);

#endif
