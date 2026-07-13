/*
 * SPDX-License-Identifier: LicenseRef-CSSL-1.0
 */

/*!
 * \brief Routines for initial UE synchronization procedure (PSS,SSS,PBCH and frame format detection)
 */
#include "PHY/defs_nr_UE.h"
#include "PHY/MODULATION/modulation_UE.h"
#include "nr_transport_proto_ue.h"
#include "PHY/NR_UE_ESTIMATION/nr_estimation.h"
#include "SCHED_NR_UE/defs.h"
#include "common/utils/nr/nr_common.h"

#include "common_lib.h"
#include <math.h>

#include "PHY/NR_REFSIG/pss_nr.h"
#include "PHY/NR_REFSIG/sss_nr.h"
#include "PHY/NR_REFSIG/nr_refsig.h"
#include "PHY/TOOLS/tools_defs.h"
#include "PHY/nr_phy_common/inc/nr_phy_common.h"
#include "nr-uesoftmodem.h"

//#define DEBUG_INITIAL_SYNCH
#define DUMP_PBCH_CH_ESTIMATES 0

// structure used for multiple SSB detection
typedef struct NR_UE_SSB {
  uint i_ssb; // i_ssb between 0 and 7 (it corresponds to ssb_index only for Lmax=4,8)
  uint n_hf; // n_hf = 0,1 for Lmax =4 or n_hf = 0 for Lmax =8,64
  double metric; // metric to order SSB hypothesis
} NR_UE_SSB;

static int ssb_sort(const void *a, const void *b)
{
  return ((NR_UE_SSB *)b)->metric - ((NR_UE_SSB *)a)->metric;
}

static bool nr_pbch_detection(const UE_nr_rxtx_proc_t *proc,
                              const NR_DL_FRAME_PARMS *frame_parms,
                              int Nid_cell,
                              int pbch_initial_symbol,
                              int ssb_start_subcarrier,
                              int *half_frame_bit,
                              int *ssb_index,
                              int *symbol_offset,
                              fapiPbch_t *result,
                              const c16_t rxdataF[][frame_parms->samples_per_slot_wCP])
{
  const int N_L = (frame_parms->Lmax == 4) ? 4 : 8;
  const int N_hf = (frame_parms->Lmax == 4) ? 2 : 1;
  NR_UE_SSB best_ssb[N_L * N_hf];
  NR_UE_SSB *current_ssb = best_ssb;
  // loops over possible pbch dmrs cases to retrieve best estimated i_ssb (and n_hf for Lmax=4) for multiple ssb detection
  for (int hf = 0; hf < N_hf; hf++) {
    for (int l = 0; l < N_L; l++) {
      // computing correlation between received DMRS symbols and transmitted sequence for current i_ssb and n_hf
      cd_t cumul = {0};
      for (int i = pbch_initial_symbol; i < pbch_initial_symbol + 3; i++) {
        c32_t meas = nr_pbch_dmrs_correlation(frame_parms,
                                              i,
                                              i - pbch_initial_symbol,
                                              Nid_cell,
                                              ssb_start_subcarrier,
                                              nr_gold_pbch(frame_parms->Lmax, Nid_cell, hf, l),
                                              rxdataF);
        csum(cumul, cumul, meas);
      }
      *current_ssb = (NR_UE_SSB){.i_ssb = l, .n_hf = hf, .metric = squaredMod(cumul)};
      current_ssb++;
    }
  }
  qsort(best_ssb, N_L * N_hf, sizeof(NR_UE_SSB), ssb_sort);

  const int nb_ant = frame_parms->nb_antennas_rx;
  for (NR_UE_SSB *ssb = best_ssb; ssb < best_ssb + N_L * N_hf; ssb++) {
    // computing channel estimation for selected best ssb
    const int estimateSz = frame_parms->symbols_per_slot * frame_parms->ofdm_symbol_size;
    __attribute__((aligned(32))) c16_t dl_ch_estimates[nb_ant][estimateSz];
    __attribute__((aligned(32))) c16_t dl_ch_estimates_time[nb_ant][frame_parms->ofdm_symbol_size];

    for(int i=pbch_initial_symbol; i<pbch_initial_symbol+3;i++)
      nr_pbch_channel_estimation(frame_parms,
                                 NULL,
                                 estimateSz,
                                 dl_ch_estimates,
                                 dl_ch_estimates_time,
                                 proc,
                                 i,
                                 i - pbch_initial_symbol,
                                 ssb->i_ssb,
                                 ssb->n_hf,
                                 ssb_start_subcarrier,
                                 rxdataF,
                                 false,
                                 Nid_cell);

    if (0
        == nr_rx_pbch(NULL,
                      proc,
                      false,
                      estimateSz,
                      dl_ch_estimates,
                      frame_parms,
                      ssb->i_ssb,
                      ssb_start_subcarrier,
                      Nid_cell,
                      result,
                      half_frame_bit,
                      ssb_index,
                      symbol_offset,
                      frame_parms->samples_per_frame_wCP,
                      rxdataF)) {
      if (DUMP_PBCH_CH_ESTIMATES) {
        write_output("pbch_ch_estimates.m", "pbch_ch_estimates", dl_ch_estimates, nb_ant * estimateSz, 1, 1);
        write_output("pbch_ch_estimates_time.m",
                     "pbch_ch_estimates_time",
                     dl_ch_estimates_time,
                     nb_ant * frame_parms->ofdm_symbol_size,
                     1,
                     1);
      }
      LOG_A(PHY, "Initial sync: pbch decoded sucessfully, ssb index %d\n", *ssb_index);
      return true;
    }
  }

  LOG_W(PHY, "Initial sync: pbch not decoded, ssb index %d\n", frame_parms->ssb_index);
  return false;
}

static void compensate_freq_offset(c16_t **x, const NR_DL_FRAME_PARMS *fp, const int offset, const int sn)
{
  double s_time = 1 / (1.0e3 * fp->samples_per_subframe); // sampling time
  double off_angle = -2 * M_PI * s_time * (offset); // offset rotation angle compensation per sample

  for (int n = sn * fp->samples_per_frame; n < (sn + 1) * fp->samples_per_frame; n++) {
    for (int ar = 0; ar < fp->nb_antennas_rx; ar++) {
      const double re = x[ar][n].r;
      const double im = x[ar][n].i;
      x[ar][n].r = (short)(round(re * cos(n * off_angle) - im * sin(n * off_angle)));
      x[ar][n].i = (short)(round(re * sin(n * off_angle) + im * cos(n * off_angle)));
    }
  }
}

/* -------------------------------------------------------------------------
 * Stage 1 - coarse CFO estimation via PSS grid search
 *
 * Sweeps a frequency grid over +/-searchBW/2 in SCS/step_div steps:
 *
 *   F = { -searchBW/2, -searchBW/2 + SCS/step_div, ..., 0, ..., +searchBW/2 }
 *
 * For each candidate deltaf in F and each Nid2 in {0,1,2}, the received
 * waveform is de-rotated by e^{-j*2*pi*deltaf*t} and cross-correlated
 * against the corresponding time-domain PSS sequence (same sliding
 * correlation used by pss_search_time_nr()). The coarse CFO estimate and
 * detected Nid2 are the joint argmax of the resulting 2-D peak search:
 *
 *   (deltaf_coarse, Nid2_hat) = argmax_{deltaf in F, Nid2} P(deltaf, Nid2)
 *
 * Default searchBW = 6*SCS (+/-3*SCS), e.g. +/-45 kHz at 15 kHz SCS,
 * which covers a LEO Doppler of up to ~+/-19.3 kHz. Default step_div = 2
 * (SCS/2 grid resolution); a larger divisor gives a finer grid at the cost
 * of more candidate frequencies to search.
 *
 * The de-rotation is done in fixed point with nr_fo_compensation()
 * (Q14 sin/cos LUT + SIMD complex multiply).
 * ------------------------------------------------------------------------- */
#define NR_CFO_COARSE_DEFAULT_SEARCH_BW_IN_SCS (6) // total grid width, in units of SCS
#define NR_CFO_COARSE_DEFAULT_STEP_DIV (2) // default grid step divisor: step = SCS/2

// Sliding correlation of one de-rotated candidate against one PSS reference; returns
// the peak correlation power (summed over antennas), its sample position, and the
// average correlation power over the search window (mirrors pss_search_time_nr()).
static int64_t nr_pss_corr_peak_rotated(const c16_t *rot_buf[],
                                        const NR_DL_FRAME_PARMS *frame_parms,
                                        const c16_t *pssRef,
                                        int search_length,
                                        int shift,
                                        int *peak_pos,
                                        int64_t *avg_value)
{
  int64_t peak_value = 0;
  int64_t sum = 0;
  int count = 0;
  int pos = 0;
  for (int n = 0; n < search_length; n += 4) {
    int64_t pss_corr_ue = 0;
    for (int ar = 0; ar < frame_parms->nb_antennas_rx; ar++) {
      const c32_t result = dot_product(pssRef, &rot_buf[ar][n], frame_parms->ofdm_symbol_size, shift);
      const c64_t r64 = {.r = result.r, .i = result.i};
      pss_corr_ue += squaredMod(r64);
    }
    sum += pss_corr_ue;
    count++;
    if (pss_corr_ue > peak_value) {
      peak_value = pss_corr_ue;
      pos = n;
    }
  }
  *peak_pos = pos;
  *avg_value = sum / count;
  return peak_value;
}

/*
 * Stage-1 coarse CFO estimator: brute-force PSS grid search.
 *
 * rxdata          : per-antenna raw IQ samples (same buffer as pss_synchro_nr())
 * frame_parms     : UE frame parameters (gives SCS, ofdm_symbol_size, nb_antennas_rx, ...)
 * pssTime         : local time-domain PSS references for Nid2 = 0,1,2
 * is              : selects which frame buffer half to search (see samples_per_frame offset below)
 * fo_flag         : refine the grid estimate with the fractional FFO estimator of pss_search_time_nr()
 * target_nid_cell : -1 for blind search over all Nid2, else restrict to GET_NID2(target_nid_cell)
 * search_start    : first sample (within the selected buffer half) to search
 * search_length   : number of samples to slide the correlation window over
 * search_bw_scs   : total grid width in units of SCS (<= 0 selects the 6*SCS default)
 * search_step_div : grid step divisor, step = SCS/search_step_div (<= 0 selects the /2 default)
 * nid2_out        : [out] detected Nid2 (0,1,2), or -1 if nothing found
 * cfo_coarse_hz   : [out] coarse CFO estimate, in Hz
 * peak_position_out : [out] sample position of the strongest correlation peak
 * peak_value_out  : [out] correlation power at the peak (for dB_fixed64())
 * avg_value_out   : [out] average correlation power over the search window (for dB_fixed64())
 *
 * Returns 0 on success, -1 if no valid peak was found (no peak, or peak below
 * the 5 x average detection threshold of pss_search_time_nr()).
 */
static int nr_cfo_coarse_search(const c16_t **rxdata,
                                const NR_DL_FRAME_PARMS *frame_parms,
                                const c16_t pssTime[NUMBER_PSS_SEQUENCE][frame_parms->ofdm_symbol_size],
                                int is,
                                bool fo_flag,
                                int target_nid_cell,
                                int search_start,
                                int search_length,
                                int search_bw_scs,
                                int search_step_div,
                                int *nid2_out,
                                int *cfo_coarse_hz,
                                int *peak_position_out,
                                int64_t *peak_value_out,
                                int64_t *avg_value_out)
{
  const int bw_scs = (search_bw_scs > 0) ? search_bw_scs : NR_CFO_COARSE_DEFAULT_SEARCH_BW_IN_SCS;
  const int step_div = (search_step_div > 0) ? search_step_div : NR_CFO_COARSE_DEFAULT_STEP_DIV;
  const int step_hz = frame_parms->subcarrier_spacing / step_div; // SCS/step_div grid spacing
  const int half_bw_hz = (bw_scs * frame_parms->subcarrier_spacing) / 2; // +/- searchBW/2
  const int half_n = half_bw_hz / step_hz; // number of steps on each side of 0
  const int n_grid = 2 * half_n + 1; // number of candidate offsets

  const int ofdm_symbol_size = frame_parms->ofdm_symbol_size;
  const int nb_ant = frame_parms->nb_antennas_rx;
  const int win_len = search_length + ofdm_symbol_size; // extra symbol so the sliding correlation can reach the peak
  const int buf_start = search_start + is * frame_parms->samples_per_frame;

  const int max_size = get_softmodem_params()->sl_mode == 0 ? NUMBER_PSS_SEQUENCE : NUMBER_PSS_SEQUENCE_SL;
  int pss_index_start, pss_index_end;
  if (target_nid_cell != -1) {
    pss_index_start = GET_NID2(target_nid_cell);
    pss_index_end = pss_index_start + 1;
  } else {
    pss_index_start = 0;
    pss_index_end = max_size;
  }

  // Single normalization shift over all PSS sequences, matching pss_search_time_nr();
  // a per-Nid2 shift would make the correlation powers incomparable across Nid2
  int maxval = 0;
  for (int j = 0; j < max_size; j++)
    for (int i = 0; i < ofdm_symbol_size; i++) {
      maxval = max(maxval, abs(pssTime[j][i].r));
      maxval = max(maxval, abs(pssTime[j][i].i));
    }
  const int shift = log2_approx(maxval);

  c16_t *rot_buf[nb_ant];
  for (int ar = 0; ar < nb_ant; ar++)
    rot_buf[ar] = malloc16(sizeof(c16_t) * win_len);

  int64_t best_peak = -1;
  int64_t best_avg = 0;
  int best_deltaf = 0;
  int best_nid2 = -1;
  int best_pos = 0;

  for (int k = 0; k < n_grid; k++) {
    const int delta_f = (k - half_n) * step_hz; // candidate CFO (Hz)

    // De-rotate the search window for this candidate frequency, all antennas.
    // Done in symbol-sized slices: nr_fo_compensation() re-seeds its chunked
    // recursive phasor from the absolute sample index at each call, so slicing
    // keeps the Q14 LUT quantization drift bounded to one symbol (its usual
    // per-symbol usage) instead of accumulating over a whole frame.
    for (int ar = 0; ar < nb_ant; ar++) {
      for (int off = 0; off < win_len; off += ofdm_symbol_size) {
        const int len = min(ofdm_symbol_size, win_len - off);
        nr_fo_compensation(delta_f,
                           frame_parms->samples_per_subframe,
                           buf_start + off,
                           &rxdata[ar][buf_start + off],
                           rot_buf[ar] + off,
                           len);
      }
    }

    for (int nid2 = pss_index_start; nid2 < pss_index_end; nid2++) {
      int pos = 0;
      int64_t avg = 0;
      const int64_t peak_value = nr_pss_corr_peak_rotated((const c16_t **)rot_buf,
                                                          frame_parms,
                                                          pssTime[nid2],
                                                          search_length,
                                                          shift,
                                                          &pos,
                                                          &avg);

      if (peak_value > best_peak) {
        best_peak = peak_value;
        best_avg = avg;
        best_deltaf = delta_f;
        best_nid2 = nid2;
        best_pos = pos;
      }
    }
  }

  int f_off = best_deltaf;
  if (fo_flag && best_nid2 >= 0) {
    // Fractional frequency offset estimation at the winning candidate, same
    // half-symbol cross-correlation as pss_search_time_nr() (Huang et al.);
    // the grid only resolves the CFO to +/-SCS/4, this recovers the residual.
    // rot_buf was overwritten by later grid points, so de-rotate the peak
    // symbol of antenna 0 again for the winning frequency.
    nr_fo_compensation(best_deltaf,
                       frame_parms->samples_per_subframe,
                       buf_start + best_pos,
                       &rxdata[0][buf_start + best_pos],
                       rot_buf[0],
                       ofdm_symbol_size);
    const int half_sz = ofdm_symbol_size >> 1;
    const c32_t r1 = dot_product(pssTime[best_nid2], rot_buf[0], half_sz, shift);
    const c32_t r2 = dot_product(pssTime[best_nid2] + half_sz, rot_buf[0] + half_sz, half_sz, shift);
    const cd_t r1d = {r1.r, r1.i}, r2d = {r2.r, r2.i};
    // fractional frequency offset: angle[(r1)'*(r2)]/pi, in units of SCS
    const double ffo_est = atan2(r1d.r * r2d.i - r2d.r * r1d.i, r1d.r * r2d.r + r1d.i * r2d.i) / M_PI;
    f_off += (int)(ffo_est * frame_parms->subcarrier_spacing);
  }

  for (int ar = 0; ar < nb_ant; ar++)
    free(rot_buf[ar]);

  *nid2_out = best_nid2;
  *cfo_coarse_hz = f_off;
  *peak_position_out = search_start + best_pos;
  *peak_value_out = (best_nid2 >= 0) ? best_peak : 0;
  *avg_value_out = best_avg;
  // same detection threshold as the full-buffer search in pss_search_time_nr()
  if (best_nid2 < 0 || best_peak < 5 * best_avg)
    return -1;
  return 0;
}

/*
 * Runs both PSS-based coarse CFO estimators on the same rxdata for side-by-side
 * comparison: the existing single-pass half-symbol atan2 estimator
 * (pss_synchro_nr(), unambiguous range +/-SCS) and the brute-force grid search
 * (nr_cfo_coarse_search(), range set by cfo_grid_search_bw_scs). Purely
 * informational: does not affect any sync/detection decision.
 *
 * plain_detected / grid_detected: false when the respective estimator's own
 * peak-strength heuristic considers the PSS not found (estimate may still be
 * returned, but is likely noise-dominated).
 */
void nr_cfo_estimator_compare(const c16_t **rxdata,
                              const NR_DL_FRAME_PARMS *frame_parms,
                              int search_frame_id,
                              int ssb_start_subcarrier,
                              int cfo_grid_search_bw_scs,
                              int cfo_grid_search_step_div,
                              int *nid2_plain,
                              double *cfo_plain_hz,
                              bool *plain_detected,
                              int *nid2_grid,
                              double *cfo_grid_hz,
                              bool *grid_detected)
{
  __attribute__((aligned(32))) c16_t pssTime[NUMBER_PSS_SEQUENCE][frame_parms->ofdm_symbol_size];
  for (int nid2 = 0; nid2 < NUMBER_PSS_SEQUENCE; nid2++)
    generate_pss_nr_time(frame_parms, nid2, ssb_start_subcarrier, pssTime[nid2]);

  // Plain single-pass PSS estimator (existing half-symbol atan2 method)
  int freq_offset_pss = 0, pss_peak = 0, pss_avg = 0;
  const int sync_pos = pss_synchro_nr(rxdata,
                                      frame_parms,
                                      pssTime,
                                      search_frame_id,
                                      true, // force FFO computation for this comparison
                                      -1, // blind search over all 3 Nid2
                                      nid2_plain,
                                      &freq_offset_pss,
                                      &pss_peak,
                                      &pss_avg);
  *cfo_plain_hz = (double)freq_offset_pss;
  *plain_detected = (sync_pos >= frame_parms->nb_prefix_samples) && (*nid2_plain >= 0);

  // Coarse grid-search estimator, same default search window as nr_search_ssb_common()
  const int search_start = 0;
  const int search_length = (search_frame_id == 0) ? frame_parms->samples_per_frame + (2 * frame_parms->ofdm_symbol_size)
                                                    : frame_parms->samples_per_frame;
  int peak_position = 0;
  int64_t peak_value = 0, avg_value = 0;
  int cfo_grid_hz_int = 0;
  const int ret = nr_cfo_coarse_search(rxdata,
                                       frame_parms,
                                       pssTime,
                                       search_frame_id,
                                       true, // fo_flag: force fractional refinement for this comparison
                                       -1, // blind search over all 3 Nid2
                                       search_start,
                                       search_length,
                                       cfo_grid_search_bw_scs,
                                       cfo_grid_search_step_div,
                                       nid2_grid,
                                       &cfo_grid_hz_int,
                                       &peak_position,
                                       &peak_value,
                                       &avg_value);
  *cfo_grid_hz = (double)cfo_grid_hz_int;
  *grid_detected = (ret == 0);
}

/*
 * Common SSB search function used by both initial sync and neighbor cell search
 */
bool nr_search_ssb_common(nr_ssb_search_params_t *params)
{
  const NR_DL_FRAME_PARMS *fp = params->frame_parms;

  const uint32_t pssTime_sz = fp->ofdm_symbol_size;
  c16_t(*pssTime)[pssTime_sz] = (c16_t(*)[pssTime_sz])params->pssTime;

  // Perform PSS search
  int nid2 = -1;
  int freq_offset_pss = 0;
  int pss_peak = 0;
  int pss_avg = 0;
  int sync_pos;

  if (params->cfo_grid_search) {
    // Alternate path: brute-force PSS grid search over a wide CFO range (Stage 1
    // coarse estimator). Opt-in for high-Doppler / NTN scenarios where the
    // single-pass pss_synchro_nr() correlation may not converge; it is much more
    // expensive than pss_synchro_nr() since it repeats the correlation for every
    // candidate frequency offset in the grid.
    const int search_start = 0;
    const int search_length =
        (params->search_frame_id == 0) ? fp->samples_per_frame + (2 * fp->ofdm_symbol_size) : fp->samples_per_frame;
    int cfo_coarse_hz = 0;
    int64_t peak_value = 0, avg_value = 0;
    const int ret = nr_cfo_coarse_search((const c16_t **)params->rxdata,
                                         fp,
                                         pssTime,
                                         params->search_frame_id,
                                         params->fo_flag,
                                         params->target_nid_cell,
                                         search_start,
                                         search_length,
                                         params->cfo_grid_search_bw_scs,
                                         params->cfo_grid_search_step_div,
                                         &nid2,
                                         &cfo_coarse_hz,
                                         &sync_pos,
                                         &peak_value,
                                         &avg_value);
    if (ret != 0)
      sync_pos = -1;
    freq_offset_pss = cfo_coarse_hz;
    pss_peak = dB_fixed64(peak_value);
    pss_avg = dB_fixed64(avg_value);
  } else {
    sync_pos = pss_synchro_nr((const c16_t **)params->rxdata,
                              fp,
                              pssTime,
                              params->search_frame_id,
                              params->fo_flag,
                              params->target_nid_cell,
                              &nid2,
                              &freq_offset_pss,
                              &pss_peak,
                              &pss_avg);
  }

  if (params->pss_peak)
    *params->pss_peak = pss_peak;
  if (params->pss_avg)
    *params->pss_avg = pss_avg;
  if (params->freq_offset_pss)
    *params->freq_offset_pss = freq_offset_pss;

  if (sync_pos < fp->nb_prefix_samples || nid2 < 0) {
    if (params->pss_detected) *params->pss_detected = false;
    if (params->sss_detected) *params->sss_detected = false;
    return false;
  }
  if (params->pss_detected) *params->pss_detected = true;

  const int ssb_offset = sync_pos - fp->nb_prefix_samples;
  if (params->ssb_offset)
    *params->ssb_offset = ssb_offset;

#ifdef DEBUG_INITIAL_SYNCH
  LOG_I(PHY, "Initial sync : Estimated PSS position %d, Nid2 %d, ssb offset %d\n", sync_pos, nid2, ssb_offset);
#endif

  // Check that SSB fits within buffer
  if (ssb_offset + NR_N_SYMBOLS_SSB * (fp->ofdm_symbol_size + fp->nb_prefix_samples) >= params->rxdata_size) {
    LOG_D(PHY,
          "SSB extends beyond buffer boundary (sync_pos %d, ssb_offset %d, buffer_size %d)\n",
          sync_pos,
          ssb_offset,
          params->rxdata_size);
    return false;
  }

  // Apply frequency offset compensation if requested
  if (params->apply_freq_offset && freq_offset_pss != 0) {
    compensate_freq_offset(params->rxdata, fp, freq_offset_pss, params->search_frame_id);
  }

  // Extract SSB symbols to frequency domain
  // Symbol ordering: 0=PSS, 1=PBCH, 2=SSS, 3=PBCH
  const uint32_t rxdataF_sz = fp->samples_per_slot_wCP;
  c16_t(*rxdataF)[rxdataF_sz] = (c16_t(*)[rxdataF_sz])params->rxdataF;
  const int sample_offset = params->search_frame_id * fp->samples_per_frame + ssb_offset;
  for (int i = 0; i < NR_N_SYMBOLS_SSB; i++) {
    nr_slot_fep(NULL, fp, 0, i, rxdataF, link_type_dl, sample_offset, (c16_t **)params->rxdata);
  }

  // Perform SSS detection
  int detected_nid_cell = -1;
  int32_t sss_metric = 0;
  uint8_t sss_phase = 0;
  int freq_offset_sss = 0;

  bool sss_detected = rx_sss_nr(fp,
                                nid2,
                                params->target_nid_cell,
                                freq_offset_pss,
                                params->ssb_start_subcarrier,
                                &detected_nid_cell,
                                &sss_metric,
                                &sss_phase,
                                &freq_offset_sss,
                                rxdataF);

  if (params->sss_metric)
    *params->sss_metric = sss_metric;
  if (params->sss_phase)
    *params->sss_phase = sss_phase;
  if (params->freq_offset_sss)
    *params->freq_offset_sss = freq_offset_sss;

  if (params->sss_detected) *params->sss_detected = (sss_detected && detected_nid_cell >= 0);

  if (!sss_detected || detected_nid_cell < 0) {
    return false;
  }

  // Check if we should exclude the serving cell
  if (params->exclude_nid_cell >= 0 && detected_nid_cell == params->exclude_nid_cell) {
    return false;
  }

  if (params->detected_nid_cell)
    *params->detected_nid_cell = detected_nid_cell;

  return true;
}

void nr_scan_ssb(void *arg)
{
  /*   Initial synchronisation
   *
   *                                 1 radio frame = 10 ms
   *     <--------------------------------------------------------------------------->
   *     -----------------------------------------------------------------------------
   *     |                                 Received UE data buffer                    |
   *     ----------------------------------------------------------------------------
   *                     --------------------------
   *     <-------------->| pss | pbch | sss | pbch |
   *                     --------------------------
   *          sync_pos            SS/PBCH block
   */

  nr_ue_ssb_scan_t *ssbInfo = (nr_ue_ssb_scan_t *)arg;
  c16_t **rxdata = ssbInfo->rxdata;
  const NR_DL_FRAME_PARMS *fp = ssbInfo->fp;

  // Generate PSS time signal for this GSCN.
  __attribute__((aligned(32))) c16_t pssTime[NUMBER_PSS_SEQUENCE][fp->ofdm_symbol_size];
  const int pss_sequence = get_softmodem_params()->sl_mode == 0 ? NUMBER_PSS_SEQUENCE : NUMBER_PSS_SEQUENCE_SL;
  for (int nid2 = 0; nid2 < pss_sequence; nid2++)
    generate_pss_nr_time(fp, nid2, ssbInfo->gscnInfo.ssbFirstSC, pssTime[nid2]);

  const uint32_t rxdataF_sz = fp->samples_per_slot_wCP;
  __attribute__((aligned(32))) c16_t rxdataF[fp->nb_antennas_rx][rxdataF_sz];

  // initial sync performed on two successive frames, if pbch passes on first frame, no need to process second frame
  // only one frame is used for simulation tools
  ssbInfo->pssDetected = false;
  ssbInfo->sssDetected = false;

  for (int frame_id = 0; frame_id < ssbInfo->nFrames && !ssbInfo->syncRes.cell_detected; frame_id++) {
    if (ssbInfo->freqOffset)
      compensate_freq_offset(rxdata, fp, ssbInfo->freqOffset, frame_id);

    int detected_nid_cell = -1;
    int ssb_offset = 0;
    int freq_offset_pss = 0;
    int freq_offset_sss = 0;
    int32_t sss_metric = 0;
    uint8_t sss_phase = 0;

    nr_ssb_search_params_t search_params = {
        .frame_parms = fp,
        .rxdata = rxdata,
        .rxdata_size = fp->samples_per_frame,
        .ssb_start_subcarrier = ssbInfo->gscnInfo.ssbFirstSC,
        .target_nid_cell = ssbInfo->targetNidCell,
        .exclude_nid_cell = -1, // No exclusion for initial sync
        .apply_freq_offset = ssbInfo->foFlag,
        .search_frame_id = frame_id,
        .fo_flag = ssbInfo->foFlag,
        .cfo_grid_search = get_nrUE_params()->cfo_grid_search,
        .cfo_grid_search_bw_scs = get_nrUE_params()->cfo_grid_search_bw_scs,
        .cfo_grid_search_step_div = get_nrUE_params()->cfo_grid_search_step_div,
        .rxdataF = rxdataF,
        .pssTime = pssTime,
        .detected_nid_cell = &detected_nid_cell,
        .ssb_offset = &ssb_offset,
        .sss_metric = &sss_metric,
        .freq_offset_pss = &freq_offset_pss,
        .freq_offset_sss = &freq_offset_sss,
        .sss_phase = &sss_phase,
        .pss_peak = &ssbInfo->pssCorrPeakPower,
        .pss_avg = &ssbInfo->pssCorrAvgPower,
        .pss_detected = &ssbInfo->pssDetected,
        .sss_detected = &ssbInfo->sssDetected,
    };

    ssbInfo->syncRes.frame_id = frame_id;
    ssbInfo->syncRes.cell_detected = nr_search_ssb_common(&search_params);

    if (!ssbInfo->syncRes.cell_detected) {
      continue;
    }

    ssbInfo->ssbOffset = ssb_offset;
    ssbInfo->nidCell = detected_nid_cell;

#ifdef DEBUG_INITIAL_SYNCH
    LOG_I(PHY,
          "TDD Normal prefix: sss detection result; %d, CellId %d metric %d, phase %d, measured offset %d\n",
          ssbInfo->syncRes.cell_detected,
          ssbInfo->nidCell,
          sss_metric,
          sss_phase,
          ssbInfo->syncRes.rx_offset);
#endif
    ssbInfo->freqOffset += freq_offset_pss + freq_offset_sss;

    if (ssbInfo->syncRes.cell_detected) { // we got sss channel
      ssbInfo->syncRes.cell_detected = nr_pbch_detection(ssbInfo->proc,
                                                         ssbInfo->fp,
                                                         ssbInfo->nidCell,
                                                         1,
                                                         ssbInfo->gscnInfo.ssbFirstSC,
                                                         &ssbInfo->halfFrameBit,
                                                         &ssbInfo->ssbIndex,
                                                         &ssbInfo->symbolOffset,
                                                         &ssbInfo->pbchResult,
                                                         rxdataF); // start pbch detection at first symbol after pss
      if (ssbInfo->syncRes.cell_detected) {
        uint32_t rsrp_avg = nr_ue_calculate_ssb_rsrp(ssbInfo->fp, rxdataF, 0, ssbInfo->gscnInfo.ssbFirstSC);
        int rsrp_db_per_re = 10 * log10(rsrp_avg);
        ssbInfo->adjust_rxgain = TARGET_RX_POWER - rsrp_db_per_re;
        LOG_I(PHY, "pbch rx ok. rsrp:%d dB/RE, adjust_rxgain:%d dB\n", rsrp_db_per_re, ssbInfo->adjust_rxgain);
      }
    }
  }

  completed_task_ans(ssbInfo->ans);
}

nr_initial_sync_t nr_initial_sync(UE_nr_rxtx_proc_t *proc,
                                  PHY_VARS_NR_UE *ue,
                                  int n_frames,
                                  nr_gscn_info_t gscnInfo[MAX_GSCN_BAND],
                                  int numGscn)
{
  NR_DL_FRAME_PARMS *fp = &ue->frame_parms;

  // Perform SSB scanning in parallel. One GSCN per thread.
  LOG_I(NR_PHY,
        "Starting cell search with center freq: %ld, bandwidth: %d. Scanning for %d number of GSCN.\n",
        fp->dl_CarrierFreq,
        fp->N_RB_DL,
        numGscn);
  DevAssert(numGscn);
  task_ans_t ans;
  init_task_ans(&ans, numGscn);
  nr_ue_ssb_scan_t ssb_info[numGscn];
  for (int s = 0; s < numGscn; s++) {
    nr_ue_ssb_scan_t *ssbInfo = &ssb_info[s];
    *ssbInfo = (nr_ue_ssb_scan_t){.gscnInfo = gscnInfo[s],
                                  .fp = &ue->frame_parms,
                                  .proc = proc,
                                  .syncRes.cell_detected = false,
                                  .nFrames = n_frames,
                                  .foFlag = ue->UE_fo_compensation,
                                  .freqOffset = ue->initial_fo,
                                  .targetNidCell = ue->target_Nid_cell};
    ssbInfo->rxdata = malloc16_clear(fp->nb_antennas_rx * sizeof(c16_t *));
    for (int ant = 0; ant < fp->nb_antennas_rx; ant++) {
      ssbInfo->rxdata[ant] = malloc16(sizeof(c16_t) * (fp->samples_per_frame * 2 + fp->ofdm_symbol_size));
      memcpy(ssbInfo->rxdata[ant], ue->common_vars.rxdata[ant], sizeof(c16_t) * fp->samples_per_frame * 2);
      memset(ssbInfo->rxdata[ant] + fp->samples_per_frame * 2, 0, fp->ofdm_symbol_size * sizeof(c16_t));
    }
    LOG_I(NR_PHY,
          "Scanning GSCN: %d, with SSB offset: %d, SSB Freq: %lf\n",
          ssbInfo->gscnInfo.gscn,
          ssbInfo->gscnInfo.ssbFirstSC,
          ssbInfo->gscnInfo.ssRef);
    ssbInfo->ans = &ans;
    task_t t = {.func = nr_scan_ssb, .args = ssbInfo};
    pushTpool(&get_nrUE_params()->Tpool, t);
  }

  // Collect the scan results
  nr_ue_ssb_scan_t *res = NULL;
  join_task_ans(&ans);
  for (int i = 0; i < numGscn; i++) {
    nr_ue_ssb_scan_t *ssbInfo = &ssb_info[i];
    if (ssbInfo->syncRes.cell_detected) {
      LOG_I(NR_PHY,
            "Cell Detected with GSCN: %d, SSB SC offset: %d, SSB Ref: %lf, PSS Corr peak: %d dB, PSS Corr Average: %d\n",
            ssbInfo->gscnInfo.gscn,
            ssbInfo->gscnInfo.ssbFirstSC,
            ssbInfo->gscnInfo.ssRef,
            ssbInfo->pssCorrPeakPower,
            ssbInfo->pssCorrAvgPower);
      // take the first cell detected
      if (!res)
        res = ssbInfo;
    }
    for (int ant = 0; ant < fp->nb_antennas_rx; ant++) {
      free(ssbInfo->rxdata[ant]);
    }
    free(ssbInfo->rxdata);
    ssbInfo->rxdata = NULL;
  }

  // Set globals based on detected cell
  if (res) {
    fp->Nid_cell = res->nidCell;
    fp->ssb_start_subcarrier = res->gscnInfo.ssbFirstSC;
    fp->half_frame_bit = res->halfFrameBit;
    fp->ssb_index = res->ssbIndex;
    ue->symbol_offset = res->symbolOffset;
    ue->common_vars.freq_offset = res->freqOffset;
    ue->adjust_rxgain = res->adjust_rxgain;
  }

  // In initial sync, we indicate PBCH to MAC after the scan is complete.
  nr_downlink_indication_t dl_indication;
  fapi_nr_rx_indication_t rx_ind = {0};
  uint16_t number_pdus = 1;
  nr_fill_dl_indication(&dl_indication, NULL, &rx_ind, proc, ue, NULL);
  nr_fill_rx_indication(&rx_ind,
                        FAPI_NR_RX_PDU_TYPE_SSB,
                        ue,
                        NULL,
                        NULL,
                        number_pdus,
                        proc,
                        res ? (void *)&res->pbchResult : NULL,
                        NULL);

  if (ue->if_inst && ue->if_inst->dl_indication)
    ue->if_inst->dl_indication(&dl_indication);

  LOG_D(PHY, "nr_initial sync ue RB_DL %d\n", fp->N_RB_DL);

  if (res) {
    // digital compensation of FFO for SSB symbols
    if (res->freqOffset && ue->UE_fo_compensation) {
      // In SA we need to perform frequency offset correction until the end of buffer because we need to decode SIB1
      // and we do not know yet in which slot it goes.
      compensate_freq_offset(ue->common_vars.rxdata, fp, res->freqOffset, res->syncRes.frame_id);
    }
    // sync at symbol ue->symbol_offset
    // computing the offset wrt the beginning of the frame
    int mu = fp->numerology_index;
    // number of symbols with different prefix length
    // every 7*(1<<mu) symbols there is a different prefix length (38.211 5.3.1)
    int n_symb_prefix0 = (res->symbolOffset / (7 * (1 << mu))) + 1;
    const int sync_pos_frame = n_symb_prefix0 * (fp->ofdm_symbol_size + fp->nb_prefix_samples0)
                               + (res->symbolOffset - n_symb_prefix0) * (fp->ofdm_symbol_size + fp->nb_prefix_samples);
    // for a correct computation of frame number to sync with the one decoded at MIB we need to take into account in which of
    // the n_frames we got sync
    ue->init_sync_frame = n_frames - 1 - res->syncRes.frame_id;

    // we also need to take into account the shift by samples_per_frame in case the if is true
    if (res->ssbOffset < sync_pos_frame) {
      res->syncRes.rx_offset = fp->samples_per_frame - sync_pos_frame + res->ssbOffset;
      ue->init_sync_frame += 1;
    } else
      res->syncRes.rx_offset = res->ssbOffset - sync_pos_frame;
  }

  if (res) {
    LOG_I(PHY, "[UE%d] In synch, rx_offset %d samples\n", ue->Mod_id, res->syncRes.rx_offset);
    LOG_I(PHY, "[UE %d] Measured Carrier Frequency offset %d Hz\n", ue->Mod_id, res->freqOffset);
  } else {
#ifdef DEBUG_INITIAL_SYNC
    LOG_I(PHY,"[UE%d] Initial sync : PBCH not ok\n",ue->Mod_id);
    LOG_I(PHY, "[UE%d] Initial sync : Estimated PSS position %d, Nid2 %d\n", ue->Mod_id, sync_pos, ue->common_vars.nid2);
    LOG_I(PHY,"[UE%d] Initial sync : Estimated Nid_cell %d, Frame_type %d\n",ue->Mod_id,
          fp->Nid_cell,fp->frame_type);
#endif
  }

  // gain control
  if (!res) { // we are not synched, so we cannot use rssi measurement (which is based on channel estimates)
    int rx_power = 0;

    // do a measurement on the best guess of the PSS
    // for (aarx=0; aarx<frame_parms->nb_antennas_rx; aarx++)
    //  rx_power += signal_energy(&ue->common_vars.rxdata[aarx][sync_pos2],
    //			frame_parms->ofdm_symbol_size+frame_parms->nb_prefix_samples);

    /*
    // do a measurement on the full frame
    for (aarx=0; aarx<frame_parms->nb_antennas_rx; aarx++)
    rx_power += signal_energy(&ue->common_vars.rxdata[aarx][0],
    frame_parms->samples_per_subframe*10);
    */

    // we might add a low-pass filter here later
    ue->measurements.rx_power_avg[0] = rx_power / fp->nb_antennas_rx;

    ue->measurements.rx_power_avg_dB[0] = dB_fixed(ue->measurements.rx_power_avg[0]);

#ifdef DEBUG_INITIAL_SYNCH
    LOG_I(PHY, "[UE%d] Initial sync failed : Estimated power: %d dB\n", ue->Mod_id, ue->measurements.rx_power_avg_dB[0]);
#endif
  } else {
    LOG_A(PHY, "Initial sync successful, PCI: %d\n", fp->Nid_cell);
  }
  //  exit_fun("debug exit");
  if (res) {
    nr_initial_sync_t result = res->syncRes;
    result.pss_detected  = res->pssDetected;
    result.sss_detected  = res->sssDetected;
    result.pss_peak_db   = res->pssCorrPeakPower;
    result.pss_avg_db    = res->pssCorrAvgPower;
    result.pbch_result   = res->pbchResult;
    return result;
  } else
    return (nr_initial_sync_t){.cell_detected = false};
}
