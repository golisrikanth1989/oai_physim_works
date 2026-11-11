/*
 * SPDX-License-Identifier: LicenseRef-CSSL-1.0
 */

#include <stdio.h>
#include <pthread.h>
#include "ue_location.h"
#include "common/config/config_userapi.h"
#include "common/utils/assertions.h"
#include "common/utils/LOG/log.h"
#include "common/utils/utils.h"

/* position configuration parameters name */
#define CONFIG_STRING_POSITION_X "x"
#define CONFIG_STRING_POSITION_Y "y"
#define CONFIG_STRING_POSITION_Z "z"

#define HELP_STRING_POSITION "Postion coordinates (x, y, z) config params"

// Position parameters config
/*----------------------------------------------------------------------------------------------------------------------------------------------------*/
/*                                            position configuration          parameters */
/*   optname                                         helpstr            paramflags    XXXptr              defXXXval type numelt */
/*----------------------------------------------------------------------------------------------------------------------------------------------------*/
// clang-format off
#define POSITION_CONFIG_PARAMS_DEF { \
  {CONFIG_STRING_POSITION_X,  HELP_STRING_POSITION, 0,        .dblptr=&(position->X),                 .defuintval=0,           TYPE_DOUBLE,     0},    \
  {CONFIG_STRING_POSITION_Y,  HELP_STRING_POSITION, 0,        .dblptr=&(position->Y),                 .defuintval=0,           TYPE_DOUBLE,     0},    \
  {CONFIG_STRING_POSITION_Z,  HELP_STRING_POSITION, 0,        .dblptr=&(position->Z),                 .defuintval=0,           TYPE_DOUBLE,     0}     \
}
// clang-format on

// allocated by ue_location_init() before the UE threads start
// the lock prevents readers from seeing a mix of old and new coordinates while a position is replaced at runtime
static position_t *positions = NULL;
static int num_positions = 0;
static pthread_mutex_t positions_lock = PTHREAD_MUTEX_INITIALIZER;

static void read_position_coordinates(char *sectionName, position_t *position)
{
  paramdef_t position_params[] = POSITION_CONFIG_PARAMS_DEF;
  int ret = config_get(config_get_if(), position_params, sizeofArray(position_params), sectionName);
  AssertFatal(ret >= 0, "configuration couldn't be performed for position name: %s", sectionName);
}

void ue_location_init(int num_ue)
{
  AssertFatal(positions == NULL, "ue_location_init() called twice\n");
  AssertFatal(num_ue > 0, "num_ue must be positive, got %d\n", num_ue);
  positions = calloc_or_fail(num_ue, sizeof(*positions));
  num_positions = num_ue;
  for (int i = 0; i < num_ue; i++) {
    char positionName[64];
    snprintf(positionName, sizeof(positionName), "position%d", i);
    read_position_coordinates(positionName, &positions[i]);
  }
}

void ue_location_set_position(int Mod_id, const position_t *position)
{
  AssertFatal(positions != NULL, "ue_location_init() has not been called\n");
  AssertFatal(Mod_id >= 0 && Mod_id < num_positions, "Mod_id must be less than NB_UE_INST. Mod_id:%d NB_UE_INST:%d", Mod_id, num_positions);
  pthread_mutex_lock(&positions_lock);
  positions[Mod_id] = *position;
  pthread_mutex_unlock(&positions_lock);
  LOG_I(UTIL, "UE %d position set to (%f, %f, %f)\n", Mod_id, position->X, position->Y, position->Z);
}

void get_position_coordinates(int Mod_id, position_t *position)
{
  AssertFatal(positions != NULL, "ue_location_init() has not been called\n");
  AssertFatal(Mod_id >= 0 && Mod_id < num_positions, "Mod_id must be less than NB_UE_INST. Mod_id:%d NB_UE_INST:%d", Mod_id, num_positions);
  pthread_mutex_lock(&positions_lock);
  *position = positions[Mod_id];
  pthread_mutex_unlock(&positions_lock);
}
