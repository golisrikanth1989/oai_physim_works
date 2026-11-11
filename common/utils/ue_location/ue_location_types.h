/*
 * SPDX-License-Identifier: LicenseRef-CSSL-1.0
 */

#ifndef __UE_LOCATION_TYPES__H__
#define __UE_LOCATION_TYPES__H__

// ECEF position in m
typedef struct position {
  double X;
  double Y;
  double Z;
} position_t;

// ECEF velocity in m/s
typedef struct velocity {
  double X;
  double Y;
  double Z;
} velocity_t;

#endif
