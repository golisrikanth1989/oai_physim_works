# SPDX-License-Identifier: LicenseRef-CSSL-1.0

add_library(ue_location ue_location.c)
target_include_directories(ue_location PUBLIC .)
target_link_libraries(ue_location PRIVATE CONFIG_LIB log_headers pthread)
