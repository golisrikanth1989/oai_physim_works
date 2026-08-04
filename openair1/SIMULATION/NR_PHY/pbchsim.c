/*
 * SPDX-License-Identifier: LicenseRef-CSSL-1.0
 */

#include <string.h>
#include <math.h>
#include <unistd.h>
#include <fcntl.h>
#include <sys/ioctl.h>
#include <sys/mman.h>
#include "common/config/config_userapi.h"
#include "common/utils/LOG/log.h"
#include "common/utils/load_module_shlib.h"
#include "common/ran_context.h" 
#include "common/utils/nr/nr_common.h"
#include "PHY/types.h"
#include "PHY/defs_nr_common.h"
#include "PHY/defs_nr_UE.h"
#include "PHY/defs_gNB.h"
#include "PHY/MODULATION/modulation_eNB.h"
#include "PHY/MODULATION/modulation_UE.h"
#include "PHY/MODULATION/nr_modulation.h"
#include "PHY/INIT/nr_phy_init.h"
#include "PHY/NR_TRANSPORT/nr_transport_proto.h"
#include "PHY/NR_UE_TRANSPORT/nr_transport_proto_ue.h"
#include "PHY/NR_REFSIG/pss_nr.h"
#include "PHY/NR_REFSIG/sss_nr.h"
#include "PHY/NR_UE_ESTIMATION/nr_estimation.h"
#include "PHY/nr_phy_common/inc/nr_phy_common.h"
#include "PHY/phy_vars.h"
#include "SCHED_NR/sched_nr.h"
#include "openair1/SIMULATION/TOOLS/sim.h"
#include "openair1/SIMULATION/RF/rf.h"
#include "openair1/SIMULATION/NR_PHY/nr_unitary_defs.h"
#include "openair1/PHY/MODULATION/nr_modulation.h"
#include <executables/softmodem-common.h>
#include <executables/nr-uesoftmodem.h>
#include "nfapi/oai_integration/vendor_ext.h"
//#define DEBUG_NR_PBCHSIM

PHY_VARS_gNB *gNB;
PHY_VARS_NR_UE *UE;
RAN_CONTEXT_t RC;
int64_t uplink_frequency_offset[MAX_NUM_CCs][4];

double cpuf;

// needed for some functions
openair0_config_t openair0_cfg[MAX_CARDS];

uint8_t const nr_rv_round_map[4] = {0, 2, 3, 1};

void inc_ref_sched_response(int _)
{
  LOG_E(PHY, "fatal\n");
  exit(1);
}
void deref_sched_response(int _)
{
  LOG_E(PHY, "fatal\n");
  exit(1);
}
static softmodem_params_t softmodem_params;
softmodem_params_t *get_softmodem_params(void) {
  return &softmodem_params;
}

nrUE_params_t nrUE_params={0};

nrUE_params_t *get_nrUE_params(void) {
  return &nrUE_params;
}

void init_downlink_harq_status(NR_DL_UE_HARQ_t *dl_harq) {}
NR_IF_Module_t *NR_IF_Module_init(int Mod_id) { return (NULL); }
nfapi_mode_t nfapi_getmode(void) { return NFAPI_MODE_UNKNOWN; }

void nr_fill_dl_indication(nr_downlink_indication_t *dl_ind,
                           fapi_nr_dci_indication_t *dci_ind,
                           fapi_nr_rx_indication_t *rx_ind,
                           const UE_nr_rxtx_proc_t *proc,
                           PHY_VARS_NR_UE *ue,
                           void *phy_data)
{
}
void nr_fill_rx_indication(fapi_nr_rx_indication_t *rx_ind,
                           uint8_t pdu_type,
                           PHY_VARS_NR_UE *ue,
                           NR_UE_DLSCH_t *dlsch0,
                           NR_UE_DLSCH_t *dlsch1,
                           uint16_t n_pdus,
                           const UE_nr_rxtx_proc_t *proc,
                           void *typeSpecific,
                           uint8_t *b)
{
}

configmodule_interface_t *uniqCfg = NULL;

/* One row of the performance-metrics sweep table */
typedef struct {
  double snr_db;
  double eps;       /* normalized CFO = cfo / SCS */
  double cfo_hz;
  double p_pss;     /* P(PSS detected)   -- is_synchronized=0 path only */
  double p_sss;     /* P(SSS detected)   -- is_synchronized=0 path only */
  double p_pbch;    /* P(PBCH CRC pass)  */
  double p_mib;     /* P(MIB payload correct) */
  double rmse_hz;   /* RMSE of CFO estimate (Hz), from whichever estimator nr_initial_sync() actually used */
  double rmse_norm; /* RMSE normalized to SCS */
  double rmse_plain_hz; /* RMSE of the plain single-pass PSS estimator (-G only, else -1) */
  double rmse_grid_hz;  /* RMSE of the coarse grid-search PSS estimator (-G only, else -1) */
} sweep_row_t;

/*
 * Frequency rotation (compensation): multiplies by e^(-j·2π·offset_hz·n/fs)
 * for n = 0..n_samp-1, in fixed point via nr_fo_compensation()
 * (Q14 sin/cos LUT + SIMD complex multiply, in place).
 * Done in symbol-sized slices: nr_fo_compensation() re-seeds its chunked
 * recursive phasor from the absolute sample index at each call, which keeps
 * the Q14 LUT quantization drift bounded to one symbol instead of
 * accumulating over the whole frame.
 */
static void apply_freq_rotation(c16_t **x, const NR_DL_FRAME_PARMS *fp,
                                 double offset_hz, int n_samp)
{
  for (int ar = 0; ar < fp->nb_antennas_rx; ar++) {
    for (int off = 0; off < n_samp; off += fp->ofdm_symbol_size) {
      const int len = min(fp->ofdm_symbol_size, n_samp - off);
      nr_fo_compensation(offset_hz, fp->samples_per_subframe, off, &x[ar][off], &x[ar][off], len);
    }
  }
}

/*
 * CP-based fractional frequency offset estimator.
 *
 * Exploits the cyclic prefix: CP is a copy of the last N_cp samples of the
 * OFDM body.  With a frequency offset f_off, the phase between CP and its
 * corresponding tail rotates by  φ = 2π·f_off·N_fft/fs  per symbol.
 * Range is ±SCS/2 Hz (same as the PSS half-symbol correlator).
 *
 * n_sym: number of OFDM symbols to process (use symbols_per_slot for one slot).
 * Returns the estimated CFO in Hz.
 */
static double estimate_cfo_cp_nr(const c16_t **rxdata,
                                  const NR_DL_FRAME_PARMS *fp,
                                  int n_sym)
{
  double phase_accum = 0.0;
  int count = 0;
  int sample_idx = 0;

  for (int s = 0; s < n_sym; s++) {
    int N_cp  = (s == 0) ? fp->nb_prefix_samples0 : fp->nb_prefix_samples;
    int N_fft = fp->ofdm_symbol_size;

    /* sum of conjugate(CP[n]) × tail[n] in fixed point, tail starts at offset
     * N_fft from symbol start; only the angle of the sum is used, so the
     * per-product normalization shift does not affect the estimate. The shift
     * (dot_product applies it to each product before accumulating) is sized so
     * the int32 accumulator cannot saturate even with full-scale samples:
     * per product < 2^31, and 2^(log2_approx(N_cp)+1) > N_cp. */
    const c32_t corr =
        dot_product(&rxdata[0][sample_idx], &rxdata[0][sample_idx + N_fft], N_cp, log2_approx(N_cp) + 1);
    if (corr.r != 0 || corr.i != 0) {
      phase_accum += atan2(corr.i, corr.r);
      count++;
    }
    sample_idx += N_cp + N_fft;
  }

  if (count == 0)
    return 0.0;

  double fs = fp->samples_per_subframe * 1000.0; /* Hz */
  return (phase_accum / count) * fs / (2.0 * M_PI * fp->ofdm_symbol_size);
}

/*
 * Ordinary least-squares line fit:  y[k] = intercept + slope * k
 * Used to separate static CFO (intercept) from linear Doppler drift (slope)
 * across successive SSB observations.
 */
static void linear_regression(const double *y, int n,
                               double *intercept, double *slope)
{
  if (n < 2) {
    *intercept = n > 0 ? y[0] : 0.0;
    *slope = 0.0;
    return;
  }
  double sum_k = 0, sum_y = 0, sum_k2 = 0, sum_ky = 0;
  for (int k = 0; k < n; k++) {
    sum_k  += k;
    sum_y  += y[k];
    sum_k2 += (double)k * k;
    sum_ky += (double)k * y[k];
  }
  double denom = (double)n * sum_k2 - sum_k * sum_k;
  if (fabs(denom) < 1e-12) {
    *intercept = sum_y / n;
    *slope = 0.0;
    return;
  }
  *slope     = ((double)n * sum_ky - sum_k * sum_y) / denom;
  *intercept = (sum_y - *slope * sum_k) / n;
}

int main(int argc, char **argv)
{
  stop = false;
  __attribute__((unused)) struct sigaction oldaction;
  sigaction(SIGINT, &sigint_action, &oldaction);

  int i,aa,start_symbol;
  double sigma2, sigma2_dB=10,SNR,snr0=-2.0,snr1=2.0;
  double cfo=0;
  double doppler_hz=0; /* Doppler frequency offset in Hz; injected per-trial as a linear ramp */
  int    n_comp_iter=0;   /* Doppler compensation iterations (PBCH DMRS refinement) */
  double eps_sweep_max=0.0; /* CFO sweep: max normalized offset ε = cfo/SCS (0 = disabled) */
  double eps_sweep_step=0.05; /* CFO sweep step in SCS units */
  uint8_t snr1set=0;
  c16_t **txdata;
  double **s_re,**s_im,**r_re,**r_im;
  //double iqim = 0.0;
  //double ip =0.0; /* replaced by ip_trial (fresh phase per noise trial) */
  //unsigned char pbch_pdu[6];
  //  int sync_pos, sync_pos_slot;
  //  FILE *rx_frame_file;
  FILE *output_fd = NULL;
  //uint8_t write_output_file=0;
  //int result;
  //int freq_offset;
  //  int subframe_offset;
  //  char fname[40], vname[40];
  int trial,n_trials=1,n_errors=0,n_errors_payload=0;
  int ret_test = 1;
  uint8_t transmission_mode = 1,n_tx=1,n_rx=1;
  uint16_t Nid_cell=0;
  uint64_t SSB_positions=0x01;
  int ssb_subcarrier_offset = 0;
  int ssb_scan_threads = 0;
  frame_type_t frame_type = TDD; /* 0=FDD, 1=TDD (default) */

  channel_desc_t *gNB2UE;

  //uint8_t extended_prefix_flag=0;
  //int8_t interf1=-21,interf2=-21;

  FILE *input_fd=NULL,*pbch_file_fd=NULL;

  //uint32_t nsymb,tx_lev,tx_lev1 = 0,tx_lev2 = 0;
  //char input_val_str[50],input_val_str2[50];
  //uint8_t frame_mod4,num_pdcch_symbols = 0;
  //double pbch_sinr;
  //int pbch_tx_ant;

  SCM_t channel_model=AWGN;//Rayleigh1_anticorr;


  int N_RB_DL=273,mu=1;

  //unsigned char frame_type = 0;
  unsigned char pbch_phase = 0;

  int frame=0;
  int frame_length_complex_samples;
  __attribute__((unused))
  int frame_length_complex_samples_no_prefix;
  NR_DL_FRAME_PARMS *frame_parms;

  int run_initial_sync=0;

  int loglvl=OAILOG_WARNING;

  float target_error_rate = 0.01;

  cpuf = get_cpu_freq_GHz();

  if ((uniqCfg = load_configmodule(argc, argv, CONFIG_ENABLECMDLINEONLY)) == 0) {
    exit_fun("[NR_PBCHSIM] Error, configuration module init failed\n");
  }

  int c;
  while ((c = getopt(argc, argv, "--:O:c:d:E:F:g:GhIj:L:m:M:n:N:o:P:R:s:S:t:w:W:x:y:z:")) != -1) {
    /* ignore long options starting with '--', option '-O' and their arguments that are handled by configmodule */
    /* with this opstring getopt returns 1 for non-option arguments, refer to 'man 3 getopt' */
    if (c == 1 || c == '-' || c == 'O')
      continue;

    printf("handling optarg %c\n",c);
    switch (c) {

    case 'c':
      ssb_subcarrier_offset = atoi(optarg);
      break;

    case 'd':
      doppler_hz = atof(optarg);
      break;

    case 'E':
      eps_sweep_max = atof(optarg);
      break;

    case 'j':
      n_comp_iter = atoi(optarg);
      break;

    /*case 'f':
      write_output_file=1;
      output_fd = fopen(optarg,"w");

      if (output_fd==NULL) {
        printf("Error opening %s\n",optarg);
        exit(-1);
      }

      break;*/

    /*case 'd':
      frame_type = 1;
      break;*/

    case 'F':
      input_fd = fopen(optarg,"r");
      if (input_fd==NULL) {
        printf("Problem with filename %s. Exiting.\n", optarg);
        exit(-1);
      }
      break;

    case 'g':
      switch((char)*optarg) {
      case 'A':
        channel_model=SCM_A;
        break;

      case 'B':
        channel_model=SCM_B;
        break;

      case 'C':
        channel_model=SCM_C;
        break;

      case 'D':
        channel_model=SCM_D;
        break;

      case 'E':
        channel_model=EPA;
        break;

      case 'F':
        channel_model=EVA;
        break;

      case 'G':
        channel_model=ETU;
        break;

      default:
        printf("Unsupported channel model! Exiting.\n");
        exit(-1);
      }

      break;

    /*
    case 'i':
      interf1=atoi(optarg);
      break;
    */

    case 'I':
      run_initial_sync=1;
      target_error_rate=0.1;
      break;

    case 'G':
      nrUE_params.cfo_grid_search = 1;
      break;

    case 'W':
      nrUE_params.cfo_grid_search_bw_scs = atoi(optarg);
      break;

    case 'w':
      nrUE_params.cfo_grid_search_step_div = atoi(optarg);
      break;

    /*
    case 'j':
      interf2=atoi(optarg);
      break;*/

    case 'L':
      loglvl = atoi(optarg);
      break;

    case 'm':
      mu = atoi(optarg);
      break;

    case 'M':
      SSB_positions = atoi(optarg);
      break;

    case 'n':
      n_trials = atoi(optarg);
      break;

    case 'N':
      Nid_cell = atoi(optarg);
      break;

    case 'o':
      cfo = atof(optarg);
#ifdef DEBUG_NR_PBCHSIM
      printf("Setting CFO to %f Hz\n",cfo);
#endif
      break;

    /*case 'p':
      extended_prefix_flag=1;
      break;*/

    case 'P':
      pbch_phase = atoi(optarg);
      if (pbch_phase>3)
        printf("Illegal PBCH phase (0-3) got %d\n",pbch_phase);
      break;

    case 'R':
      N_RB_DL = atoi(optarg);
      break;

    case 's':
      snr0 = atof(optarg);
#ifdef DEBUG_NR_PBCHSIM
      printf("Setting SNR0 to %f\n",snr0);
#endif
      break;

    case 'S':
      snr1 = atof(optarg);
      snr1set=1;
#ifdef DEBUG_NR_PBCHSIM
      printf("Setting SNR1 to %f\n",snr1);
#endif
      break;

    case 't':
      frame_type = (frame_type_t)atoi(optarg);
      if (frame_type != FDD && frame_type != TDD) {
        printf("Invalid frame type %d. Use 0=FDD, 1=TDD.\n", frame_type);
        exit(-1);
      }
      break;

    case 'x':
      transmission_mode=atoi(optarg);

      if ((transmission_mode!=1) && (transmission_mode!=2) && (transmission_mode!=6)) {
        printf("Unsupported transmission mode %d. Exiting.\n",transmission_mode);
        exit(-1);
      }

      break;

    case 'y':
      n_tx=atoi(optarg);
      if ((n_tx==0) || (n_tx>2)) {
        printf("Unsupported number of TX antennas %d. Exiting.\n", n_tx);
        exit(-1);
      }
      break;

    case 'z':
      n_rx=atoi(optarg);
      if ((n_rx==0) || (n_rx>2)) {
        printf("Unsupported number of RX antennas %d. Exiting.\n", n_rx);
        exit(-1);
      }
      break;

    default:
    case 'h':
      printf(
          "OAI_RNGSEED=xxx ./%s -F input_filename -g channel_mod -h(elp) -I(nitial sync) -L log_lvl -n n_frames -M SSBs -n frames "
          "-N cell_id -o FO -P phase -R RBs -s snr0 -S snr1 -x transmission_mode -y TXant -z RXant\n",
          argv[0]);
      //printf("-A Interpolation_filname Run with Abstraction to generate Scatter plot using interpolation polynomial in file\n");
      printf("-c SSB subcarrier offset\n");
      printf("-d Doppler frequency in Hz (linear ramp per SSB period, simulates constant-velocity UE)\n");
      printf("-E CFO sweep max normalized offset (e.g. 0.5 sweeps eps from 0 to 0.5 at SNR=snr0)\n");
      printf("-j Doppler compensation iterations: PBCH DMRS estimate → rotate → re-decode (default 0)\n");
      //printf("-C Generate Calibration information for Abstraction (effective SNR adjustment to remove Pe bias w.r.t. AWGN)\n");
      //printf("-f Output filename (.txt format) for Pe/SNR results\n");
      printf("-F Input filename (.txt format) for RX conformance testing\n");
      printf("-g [A,B,C,D,E,F,G] Use 3GPP SCM (A,B,C,D) or 36-101 (E-EPA,F-EVA,G-ETU) models (ignores delay spread and Ricean factor)\n");
      printf("-G Enable coarse CFO grid search (Stage 1) during initial sync (-I) instead of single-pass PSS correlation. Use for large CFO/Doppler\n");
      printf("-h This message\n");
      //printf("-i Relative strength of first intefering eNB (in dB) - cell_id mod 3 = 1\n");
      printf("-I run initial sync with target error rate 0.1\n");
      //printf("-j Relative strength of second intefering eNB (in dB) - cell_id mod 3 = 2\n");
      printf("-L set the log level (-1 disable, 0 error, 1 warning, 2 info, 3 debug, 4 trace)\n");
      printf("-m Numerology index\n");
      printf("-M Multiple SSB positions in burst\n");
      printf("-n Number of frames to simulate\n");
      printf("-N Nid_cell\n");
      printf("-o Carrier frequency offset in Hz\n");
      //printf("-O oversampling factor (1,2,4,8,16)\n");
      //printf("-p Use extended prefix mode\n");
      printf("-P PBCH phase, allowed values 0-3\n");
      printf("-R N_RB_DL\n");
      printf("-s Starting SNR, runs from SNR0 to SNR0 + 10 dB if not -S given. If -n 1, then just SNR is simulated\n");
      printf("-S Ending SNR, runs from SNR0 to SNR1\n");
      printf("-t Frame type: 0=FDD, 1=TDD (default). FDD: mu=0 uses band-1 (DL 2110 MHz/UL 1920 MHz), mu=1 uses band-3 (DL 1845 MHz/UL 1748 MHz)\n");
      printf("-W Total CFO grid search bandwidth in units of SCS, used with -G (default 6, i.e. +/-3xSCS)\n");
      printf("-w CFO grid search step divisor, used with -G: step = SCS/w (default 2, i.e. SCS/2; larger = finer but slower)\n");
      printf("-x Transmission mode (1,2,6 for the moment)\n");
      printf("-y Number of TX antennas used in eNB\n");
      printf("-z Number of RX antennas used in UE\n");
      exit (-1);
      break;
    }
  }

  randominit();

  logInit();
  set_glog(loglvl);
  /* initialize the sin/cos LUT used by nr_fo_compensation() */
  InitSinLUT();

  if (snr1set==0)
    snr1 = snr0+10;

  printf("Initializing gNodeB for mu %d, N_RB_DL %d\n",mu,N_RB_DL);


  RC.gNB = (PHY_VARS_gNB**) malloc(sizeof(PHY_VARS_gNB *));
  RC.gNB[0] = malloc16_clear(sizeof(*(RC.gNB[0])));
  gNB = RC.gNB[0];
  gNB->ofdm_offset_divisor = UINT_MAX;
  frame_parms = &gNB->frame_parms; //to be initialized I suppose (maybe not necessary for PBCH)
  frame_parms->nb_antennas_tx = n_tx;
  frame_parms->nb_antennas_rx = n_rx;
  frame_parms->nb_antenna_ports_gNB = n_tx;
  frame_parms->N_RB_DL = N_RB_DL;
  frame_parms->Nid_cell = Nid_cell;
  frame_parms->ssb_type = nr_ssb_type_C;
  frame_parms->freq_range = mu<2 ? FR1 : FR2;

  nr_phy_config_request_sim(gNB, N_RB_DL, N_RB_DL, mu, Nid_cell, SSB_positions);

  if (frame_type == FDD) {
    if (mu > 1) {
      printf("FDD is not supported for mu=%d (FR2 is TDD only). Exiting.\n", mu);
      exit(-1);
    }
    gNB->gNB_config.cell_config.frame_duplex_type.value = FDD;
    switch (mu) {
      case 0: /* band 1: DL 2110 MHz, UL 1920 MHz */
        frame_parms->dl_CarrierFreq = 2110000000ULL;
        frame_parms->ul_CarrierFreq = 1920000000ULL;
        break;
      case 1: /* band 3: DL 1845 MHz, UL 1748 MHz */
        frame_parms->dl_CarrierFreq = 1845000000ULL;
        frame_parms->ul_CarrierFreq = 1748000000ULL;
        break;
    }
    nr_init_frame_parms(&gNB->gNB_config, frame_parms);
    init_symbol_rotation(frame_parms);
    init_timeshift_rotation(frame_parms);
    printf("FDD mode: DL=%.0f MHz  UL=%.0f MHz  Lmax=%d\n",
           frame_parms->dl_CarrierFreq / 1e6, frame_parms->ul_CarrierFreq / 1e6,
           frame_parms->Lmax);
  } else {
    gNB->gNB_config.tdd_table.tdd_period.value = 6;
    do_tdd_config_sim(gNB, mu);
    printf("TDD mode: Lmax=%d\n", frame_parms->Lmax);
  }

  phy_init_nr_gNB(gNB);
  frame_parms->ssb_start_subcarrier = 12 * gNB->gNB_config.ssb_table.ssb_offset_point_a.value + ssb_subcarrier_offset;
  initFloatingCoresTpool(ssb_scan_threads, &nrUE_params.Tpool, false, "UE-tpool");

  int n_hf = 0;
  int cyclic_prefix_type = NFAPI_CP_NORMAL;

  double fs=0, eps;
  double scs = 15000.0 * (1 << mu); /* Hz: 15k/30k/120k for mu=0/1/3 */
  double txbw, rxbw;
  get_samplerate_and_bw(mu, N_RB_DL, frame_parms->threequarter_fs, &fs, &txbw, &rxbw);

  // cfo with respect to sub-carrier spacing
  eps = cfo/scs;

  // computation of integer and fractional FO to compare with estimation results
  int IFO;
  if(eps!=0.0){
	printf("Introducing a CFO of %lf relative to SCS of %d kHz\n",eps,(int)(scs/1000));
	if (eps>0)
  	  IFO=(int)(eps+0.5);
	else
	    IFO=(int)(eps-0.5);
	printf("FFO = %lf; IFO = %d\n",eps-IFO,IFO);
  }
  if (doppler_hz != 0.0) {
    double eps_dop = doppler_hz / scs;
    int IFO_dop = (int)(eps_dop + (eps_dop > 0 ? 0.5 : -0.5));
    printf("Doppler frequency: %.2f Hz (FFO=%.4f SCS, IFO=%d SCS)\n",
           doppler_hz, eps_dop - IFO_dop, IFO_dop);
    printf("Each trial represents one SSB period (T_ssb=20 ms); total Doppler ramp = %.2f Hz over %d trials\n",
           doppler_hz * (n_trials - 1), n_trials);
  }

  gNB2UE = new_channel_desc_scm(n_tx, n_rx, channel_model, fs, 0, txbw, 300e-9, 0.0, CORR_LEVEL_LOW, 0, 0, 0, 0);

  if (gNB2UE==NULL) {
	printf("Problem generating channel model. Exiting.\n");
    exit(-1);
  }

  frame_length_complex_samples = frame_parms->samples_per_subframe*NR_NUMBER_OF_SUBFRAMES_PER_FRAME;
  frame_length_complex_samples_no_prefix = frame_parms->samples_per_subframe_wCP;

  s_re = malloc(2*sizeof(double*));
  s_im = malloc(2*sizeof(double*));
  r_re = malloc(2*sizeof(double*));
  r_im = malloc(2*sizeof(double*));
  txdata = calloc(2, sizeof(c16_t*));

  for (i=0; i<2; i++) {


    s_re[i] = malloc16_clear(frame_length_complex_samples*sizeof(double));
    s_im[i] = malloc16_clear(frame_length_complex_samples*sizeof(double));
    r_re[i] = malloc16_clear(frame_length_complex_samples*sizeof(double));
    r_im[i] = malloc16_clear(frame_length_complex_samples*sizeof(double));
    printf("Allocating %d samples for txdata\n",frame_length_complex_samples);
    txdata[i] = malloc16_clear(frame_length_complex_samples * sizeof(c16_t));
  }

  if (pbch_file_fd!=NULL) {
    load_pbch_desc(pbch_file_fd);
  }


  //configure UE

  UE = malloc16_clear(sizeof(*UE));
  memcpy(&UE->frame_parms,frame_parms,sizeof(UE->frame_parms));
  //phy_init_nr_top(UE); //called from init_nr_ue_signal
  if (run_initial_sync==1)  UE->is_synchronized = 0;
  else                      UE->is_synchronized = 1;
                      
  if (eps != 0.0 || doppler_hz != 0.0)
    UE->UE_fo_compensation = 1; /* enable FO compensation when any offset is injected */

  if (init_nr_ue_signal(UE, 1) != 0) {
    printf("Error at UE NR initialisation\n");
    exit(-1);
  }

  // generate signal
  const uint32_t rxdataF_sz = UE->frame_parms.samples_per_slot_wCP;
  __attribute__ ((aligned(32))) c16_t rxdataF[UE->frame_parms.nb_antennas_rx][rxdataF_sz];
  nfapi_nr_dl_tti_ssb_pdu ssb_pdu[64] = {0};
  if (input_fd==NULL) {

    for (i=0; i<frame_parms->Lmax; i++) {
      if((SSB_positions >> i) & 0x01) {

        const int sc_offset = frame_parms->freq_range == FR1 ? ssb_subcarrier_offset<<mu : ssb_subcarrier_offset;
        const int prb_offset = frame_parms->freq_range == FR1 ? gNB->gNB_config.ssb_table.ssb_offset_point_a.value<<mu : gNB->gNB_config.ssb_table.ssb_offset_point_a.value << (mu - 2);
        ssb_pdu[i].ssb_pdu_rel15.bchPayload = 0x55dd33;
        ssb_pdu[i].ssb_pdu_rel15.SsbBlockIndex = i;
        ssb_pdu[i].ssb_pdu_rel15.SsbSubcarrierOffset = sc_offset;
        ssb_pdu[i].ssb_pdu_rel15.ssbOffsetPointA = prb_offset;

        start_symbol = nr_get_ssb_start_symbol(frame_parms,i);
        int slot = start_symbol/14;

        for (aa=0; aa<gNB->frame_parms.nb_antennas_tx; aa++)
          memset(gNB->common_vars.txdataF[0][aa], 0, frame_parms->samples_per_slot_wCP * sizeof(int32_t));

        nr_common_signal_procedures (gNB,frame,slot, &ssb_pdu[i]);

        int samp = get_samples_slot_timestamp(frame_parms, slot);
        for (aa = 0; aa < gNB->frame_parms.nb_antennas_tx; aa++) {
          c16_t fft_in_buff[frame_parms->ofdm_symbol_size * frame_parms->symbols_per_slot] __attribute__((aligned(64)));
          memset(fft_in_buff, 0, sizeof(fft_in_buff));
          if (cyclic_prefix_type == 1) {
            apply_nr_rotation_TX(frame_parms,
                                 gNB->common_vars.txdataF[0][aa],
                                 true,
                                 frame_parms->symbol_rotation[0],
                                 slot,
                                 frame_parms->N_RB_DL,
                                 0,
                                 12);

            fft_shift(gNB->common_vars.txdataF[0][aa],
                      frame_parms->ofdm_symbol_size,
                      frame_parms->N_RB_DL,
                      fft_in_buff,
                      frame_parms->ofdm_symbol_size,
                      0,
                      12);

            PHY_ofdm_mod((int *)fft_in_buff,
                         (int *)&txdata[aa][samp],
                         frame_parms->ofdm_symbol_size,
                         12,
                         frame_parms->nb_prefix_samples,
                         CYCLIC_PREFIX);
          } else {
            apply_nr_rotation_TX(frame_parms,
                                 gNB->common_vars.txdataF[0][aa],
                                 true,
                                 frame_parms->symbol_rotation[0],
                                 slot,
                                 frame_parms->N_RB_DL,
                                 0,
                                 14);

            fft_shift(gNB->common_vars.txdataF[0][aa],
                      frame_parms->ofdm_symbol_size,
                      frame_parms->N_RB_DL,
                      fft_in_buff,
                      frame_parms->ofdm_symbol_size,
                      0,
                      14);

            PHY_ofdm_mod((int *)fft_in_buff,
                         (int *)&txdata[aa][samp],
                         frame_parms->ofdm_symbol_size,
                         1,
                         frame_parms->nb_prefix_samples0,
                         CYCLIC_PREFIX);

            PHY_ofdm_mod((int *)fft_in_buff + frame_parms->ofdm_symbol_size,
                         (int *)&txdata[aa][samp + frame_parms->nb_prefix_samples0 + frame_parms->ofdm_symbol_size],
                         frame_parms->ofdm_symbol_size,
                         13,
                         frame_parms->nb_prefix_samples,
                         CYCLIC_PREFIX);
          }
        }
      }
    }
    LOG_M("txsigF0.m", "txsF0", gNB->common_vars.txdataF[0][0], frame_parms->samples_per_slot_wCP, 1, 1);
    if (gNB->frame_parms.nb_antennas_tx > 1)
      LOG_M("txsigF1.m", "txsF1", gNB->common_vars.txdataF[0][1], frame_parms->samples_per_slot_wCP, 1, 1);

  } else {
    printf("Reading %d samples from file to antenna buffer %d\n",frame_length_complex_samples,0);
    UE->UE_fo_compensation = 1; // perform fo compensation when samples from file are used
    if (fread(txdata[0],
        sizeof(int32_t),
        frame_length_complex_samples,
        input_fd) != frame_length_complex_samples) {
      printf("error reading from file\n");
      //exit(-1);
    }
  }

  LOG_M("txsig0.m","txs0", txdata[0],frame_length_complex_samples,1,1);
  if (gNB->frame_parms.nb_antennas_tx>1)
    LOG_M("txsig1.m","txs1", txdata[1],frame_length_complex_samples,1,1);

  if (output_fd) 
    fwrite(txdata[0],sizeof(int32_t),frame_length_complex_samples,output_fd);

  /*int txlev = signal_energy(&txdata[0][5*frame_parms->ofdm_symbol_size + 4*frame_parms->nb_prefix_samples + frame_parms->nb_prefix_samples0],
		  	  	  	  	    frame_parms->ofdm_symbol_size + frame_parms->nb_prefix_samples);
  printf("txlev %d (%f)\n",txlev,10*log10(txlev));*/

  
  /* Per-trial frequency estimate arrays (reused across sweep points) */
  const double T_ssb_s = 0.02; /* seconds — 5G NR default SSB periodicity */
  double *cfo_est_sync = calloc(n_trials, sizeof(double));
  double *cfo_est_cp   = calloc(n_trials, sizeof(double));

  /* ---- CFO sweep setup -------------------------------------------------- */
  /* Build the array of CFO values to test.  Default: just the given -o value. */
  double cfo_pts[200];
  int n_cfo_pts = 1;
  cfo_pts[0] = cfo;

  if (eps_sweep_max > 0.0) {
    n_cfo_pts = 0;
    for (double e = 0.0; e <= eps_sweep_max + 1e-9; e += eps_sweep_step) {
      if (n_cfo_pts < 200) cfo_pts[n_cfo_pts++] = e * scs;
    }
    /* For CFO sweep, run a single SNR point = snr0 */
    snr1 = snr0 + 0.001;
    printf("CFO sweep: %d points  eps=[0 … %.2f]  SNR=%.1f dB  trials=%d\n",
           n_cfo_pts, eps_sweep_max, snr0, n_trials);
    printf("# %-8s %-10s %-8s %-8s %-8s %-8s %-10s %-10s\n",
           "eps", "CFO(Hz)", "P_PSS", "P_SSS", "P_PBCH", "P_MIB", "RMSE(Hz)", "RMSE(norm)");
  }

  /* ---- Sweep result storage --------------------------------------------- */
#define MAX_SWEEP_PTS 2000
  sweep_row_t *sweep_results = calloc(MAX_SWEEP_PTS, sizeof(sweep_row_t));
  int n_sweep_pts = 0;

  /* ======================================================================== */
  /* Outer loop: over CFO sweep points (n=1 for normal SNR sweep mode)        */
  /* ======================================================================== */
  for (int ci = 0; ci < n_cfo_pts && !stop; ci++) {

    double cur_cfo = cfo_pts[ci]; /* base CFO for this sweep point */

  for (SNR = snr0; SNR < snr1 && !stop; SNR+=.2) {

    n_errors = 0;
    n_errors_payload = 0;

    /* Accumulators reset per SNR/CFO point */
    double sum_sync = 0, sum_sq_err_sync = 0;
    double sum_cp   = 0, sum_sq_err_cp   = 0;
    int n_valid_sync = 0;
    int n_det_pss = 0, n_det_sss = 0, n_det_pbch = 0, n_det_mib = 0;

    /* PSS estimator comparison (plain single-pass vs. coarse grid search), only
     * computed when -G is given since the grid search is expensive. */
    double sum_pss_plain = 0, sum_sq_err_pss_plain = 0;
    double sum_pss_grid  = 0, sum_sq_err_pss_grid  = 0;
    int n_weak_pss_plain = 0, n_weak_pss_grid = 0;

    for (trial = 0; trial < n_trials && !stop; trial++) {

      for (i=0; i<frame_length_complex_samples; i++) {
        for (aa=0; aa<frame_parms->nb_antennas_tx; aa++) {
          r_re[aa][i] = (double)txdata[aa][i].r;
          r_im[aa][i] = (double)txdata[aa][i].i;
        }
      }

      // multipath channel
      //multipath_channel(gNB2UE,s_re,s_im,r_re,r_im,frame_length_complex_samples,0);

      //AWGN
      sigma2_dB = 20*log10((double)AMP/4)-SNR;
      sigma2 = pow(10,sigma2_dB/10);

      /* Total frequency offset for this trial.
       * doppler_hz models a linear Doppler ramp across successive SSB bursts:
       *   f_total(trial) = cfo  +  doppler_hz × trial × T_ssb
       * This corresponds to a UE with constant acceleration such that the
       * accumulated Doppler shift grows linearly with time. */
      double cfo_total = cur_cfo + doppler_hz * trial * T_ssb_s;
      double ip_trial  = 0.0; /* fresh phase for each independent noise trial */

      if (cfo_total != 0.0)
        rf_rx(r_re,  // real part of txdata
           r_im,  // imag part of txdata
           NULL,  // interference real part
           NULL, // interference imag part
           0,  // interference power
           frame_parms->nb_antennas_rx,  // number of rx antennas
           frame_length_complex_samples,  // number of samples in frame
           1.0e9/fs,   //sampling time (ns)
           cfo_total,  // frequency offset in Hz (static CFO + Doppler ramp)
           0.0, // drift (not implemented)
           0.0, // noise figure (not implemented)
           0.0, // rx gain in dB ?
           200, // 3rd order non-linearity in dB ?
           &ip_trial, // fresh phase per trial
           30.0e3,  // phase noise cutoff in kHz
           -500.0, // phase noise amplitude in dBc
           0.0,  // IQ imbalance (dB),
           0.0); // IQ phase imbalance (rad)

      for (i=0; i<frame_length_complex_samples; i++) {
        for (aa=0; aa<frame_parms->nb_antennas_rx; aa++) {
          UE->common_vars.rxdata[aa][i].r = (short)(r_re[aa][i] + sqrt(sigma2 / 2) * gaussdouble(0.0, 1.0));
          UE->common_vars.rxdata[aa][i].i = (short)(r_im[aa][i] + sqrt(sigma2 / 2) * gaussdouble(0.0, 1.0));
        }
      }

      /* CP-based FFO estimation on raw rxdata (before any sync compensation).
       * Process one slot's worth of symbols for speed; range ±SCS/2 Hz. */
      double est_cp = estimate_cfo_cp_nr((const c16_t **)UE->common_vars.rxdata,
                                          frame_parms,
                                          frame_parms->symbols_per_slot);
      cfo_est_cp[trial] = est_cp;
      sum_cp += est_cp;
      double err_cp = cfo_total - est_cp;
      sum_sq_err_cp += err_cp * err_cp;

      /* Side-by-side comparison of the plain single-pass PSS estimator vs. the
       * coarse grid search, on the exact same rxdata. Only run with -G: the
       * grid search is much more expensive than the rest of one trial.
       * Hoisted out of the block below so cfo_grid_hz is still available
       * afterward, for the direct-decode pre-compensation step. */
      int nid2_plain = -1, nid2_grid = -1;
      double cfo_plain_hz = 0.0, cfo_grid_hz = 0.0;
      bool plain_detected = false, grid_detected = false;
      if (nrUE_params.cfo_grid_search) {
        nr_cfo_estimator_compare((const c16_t **)UE->common_vars.rxdata,
                                 frame_parms,
                                 0,
                                 frame_parms->ssb_start_subcarrier,
                                 nrUE_params.cfo_grid_search_bw_scs,
                                 nrUE_params.cfo_grid_search_step_div,
                                 &nid2_plain,
                                 &cfo_plain_hz,
                                 &plain_detected,
                                 &nid2_grid,
                                 &cfo_grid_hz,
                                 &grid_detected);

        sum_pss_plain += cfo_plain_hz;
        double err_pss_plain = cfo_total - cfo_plain_hz;
        sum_sq_err_pss_plain += err_pss_plain * err_pss_plain;
        if (!plain_detected) n_weak_pss_plain++;

        sum_pss_grid += cfo_grid_hz;
        double err_pss_grid = cfo_total - cfo_grid_hz;
        sum_sq_err_pss_grid += err_pss_grid * err_pss_grid;
        if (!grid_detected) n_weak_pss_grid++;

        printf("  [trial %3d] true=%.1f Hz  PSS-plain=%.1f Hz (err=%.1f%s)  PSS-grid=%.1f Hz (err=%.1f%s)\n",
               trial, cfo_total,
               cfo_plain_hz, err_pss_plain, plain_detected ? "" : ", weak",
               cfo_grid_hz, err_pss_grid, grid_detected ? "" : ", weak");
      }

      /* Direct-decode path (no -I) pre-compensation + PSS/SSS diagnostic.
       * Unlike the -I path, this branch otherwise applies zero CFO correction
       * before its first decode attempt (only the -j DMRS loop refines
       * afterward, and only if -j>0), and never checks PSS/SSS at all since
       * the SSB position/Nid_cell are assumed known (ground truth). Add:
       * (a) a real pre-compensation using whichever PSS estimator matches -G,
       * (b) an independent PSS/SSS-based cell-ID check, purely diagnostic. */
      if (UE->is_synchronized == 1) {
        double precomp_hz;
        int nid2_for_sss = -1;
        bool pss_ok = false;

        if (nrUE_params.cfo_grid_search) {
          precomp_hz = cfo_grid_hz; // already computed by the -G block above
          nid2_for_sss = nid2_grid;
          pss_ok = grid_detected;
        } else {
          __attribute__((aligned(32))) c16_t pssTimePre[NUMBER_PSS_SEQUENCE][frame_parms->ofdm_symbol_size];
          for (int nid2 = 0; nid2 < NUMBER_PSS_SEQUENCE; nid2++)
            generate_pss_nr_time(frame_parms, nid2, frame_parms->ssb_start_subcarrier, pssTimePre[nid2]);
          int nid2_pre = -1, pss_peak_pre = 0, pss_avg_pre = 0, freq_offset_pss_pre = 0;
          const int sync_pos_pre = pss_synchro_nr((const c16_t **)UE->common_vars.rxdata,
                                                  frame_parms,
                                                  pssTimePre,
                                                  0, // search_frame_id
                                                  true, // fo_flag
                                                  -1, // blind search over all 3 Nid2
                                                  &nid2_pre,
                                                  &freq_offset_pss_pre,
                                                  &pss_peak_pre,
                                                  &pss_avg_pre);
          precomp_hz = (double)freq_offset_pss_pre;
          nid2_for_sss = nid2_pre;
          pss_ok = (sync_pos_pre >= frame_parms->nb_prefix_samples) && (nid2_pre >= 0);
        }
        apply_freq_rotation(UE->common_vars.rxdata, frame_parms, precomp_hz, frame_parms->samples_per_frame);

        /* Independent SSS check: build the SSB-relative (0=PSS,1=PBCH,2=SSS,3=PBCH)
         * frequency-domain block at the known SSB position (same sample-offset
         * formula nr_initial_sync() uses), then run rx_sss_nr() with the
         * PSS-estimated Nid2 to get an independent Nid1/Nid_cell estimate. */
        int detected_nid_cell = -1;
        bool sss_ok = false;
        if (pss_ok) {
          const int mu_local = frame_parms->numerology_index;
          const int n_symb_prefix0 = (UE->symbol_offset / (7 * (1 << mu_local))) + 1;
          const int sample_offset_ssb =
              n_symb_prefix0 * (frame_parms->ofdm_symbol_size + frame_parms->nb_prefix_samples0)
              + (UE->symbol_offset - n_symb_prefix0) * (frame_parms->ofdm_symbol_size + frame_parms->nb_prefix_samples);
          const uint32_t rxdataF_ssb_sz = frame_parms->samples_per_slot_wCP;
          __attribute__((aligned(32))) c16_t rxdataF_ssb[frame_parms->nb_antennas_rx][rxdataF_ssb_sz];
          for (int i = 0; i < NR_N_SYMBOLS_SSB; i++)
            nr_slot_fep(NULL, frame_parms, 0, i, rxdataF_ssb, link_type_dl, sample_offset_ssb, UE->common_vars.rxdata);

          int32_t sss_metric = 0;
          uint8_t sss_phase = 0;
          int freq_offset_sss = 0;
          sss_ok = rx_sss_nr(frame_parms,
                             nid2_for_sss,
                             -1, // blind search over all Nid1
                             (int)lround(precomp_hz),
                             frame_parms->ssb_start_subcarrier,
                             &detected_nid_cell,
                             &sss_metric,
                             &sss_phase,
                             &freq_offset_sss,
                             rxdataF_ssb)
                   && (detected_nid_cell >= 0);
        }

        const int true_nid1 = GET_NID1(Nid_cell), true_nid2 = GET_NID2(Nid_cell);
        const int est_nid1 = sss_ok ? GET_NID1(detected_nid_cell) : -1;
        printf("  [trial %3d] PSS %-12s (Nid2=%2d)  SSS %-12s (Nid1=%3d)  "
               "True Nid_cell=%3d (Nid1=%3d,Nid2=%d)  Est Nid_cell=%-4s (Nid1=%3d,Nid2=%2d)  %s\n",
               trial,
               pss_ok ? "detected" : "NOT detected", nid2_for_sss,
               sss_ok ? "detected" : "NOT detected", est_nid1,
               Nid_cell, true_nid1, true_nid2,
               sss_ok ? "yes" : "N/A", est_nid1, nid2_for_sss,
               sss_ok ? (detected_nid_cell == Nid_cell ? "MATCH" : "MISMATCH") : "");

        printf("  [trial %3d] direct-decode pre-compensation (%s): %.1f Hz\n",
               trial, nrUE_params.cfo_grid_search ? "grid-search" : "plain PSS", precomp_hz);
      }

      if (n_trials==1) {
        LOG_M("rxsig0.m", "rxs0", UE->common_vars.rxdata[0], frame_parms->samples_per_frame, 1, 1);
        if (gNB->frame_parms.nb_antennas_tx > 1)
          LOG_M("rxsig1.m", "rxs1", UE->common_vars.rxdata[1], frame_parms->samples_per_frame, 1, 1);
      }
      printf("UE is_synchronized %d\n",UE->is_synchronized);
      if (UE->is_synchronized == 0) {
        UE_nr_rxtx_proc_t proc = {0};
        nr_gscn_info_t gscnInfo[MAX_GSCN_BAND] = {0};
        const int numGscn = 1;
        gscnInfo[0].ssbFirstSC = frame_parms->ssb_start_subcarrier;
        nr_initial_sync_t ret = nr_initial_sync(&proc, UE, 1, gscnInfo, numGscn);
        printf("nr_initial_sync1 returns %s\n", ret.cell_detected ? "cell detected" : "cell not detected");
        /* Track per-stage detection from new nr_initial_sync_t fields */
        if (ret.pss_detected) n_det_pss++;
        if (ret.sss_detected) n_det_sss++;

        /* True vs. estimated cell ID: nr_initial_sync() writes frame_parms->Nid_cell
         * only on success (ret.cell_detected), so it can't be trusted otherwise --
         * it may still hold a stale value from an earlier successful trial. */
        {
          const int true_nid1 = GET_NID1(Nid_cell), true_nid2 = GET_NID2(Nid_cell);
          const int est_nid_cell = ret.cell_detected ? UE->frame_parms.Nid_cell : -1;
          const int est_nid1 = ret.cell_detected ? GET_NID1(est_nid_cell) : -1;
          const int est_nid2 = ret.cell_detected ? GET_NID2(est_nid_cell) : -1;
          printf("  [trial %3d] PSS %-12s  SSS %-12s  "
                 "True Nid_cell=%3d (Nid1=%3d,Nid2=%d)  Est Nid_cell=%-4s (Nid1=%3d,Nid2=%2d)  %s\n",
                 trial,
                 ret.pss_detected ? "detected" : "NOT detected",
                 ret.sss_detected ? "detected" : "NOT detected",
                 Nid_cell, true_nid1, true_nid2,
                 ret.cell_detected ? "yes" : "N/A", est_nid1, est_nid2,
                 ret.cell_detected ? (est_nid_cell == Nid_cell ? "MATCH" : "MISMATCH") : "");
        }

        if (!ret.cell_detected) {
          n_errors++;
          cfo_est_sync[trial] = 0.0;
        } else {
          n_det_pbch++;
          /* PSS+SSS combined estimate stored by nr_initial_sync */
          double est_sync = UE->common_vars.freq_offset;
          cfo_est_sync[trial] = est_sync;
          sum_sync += est_sync;
          double err_sync = cfo_total - est_sync;
          sum_sq_err_sync += err_sync * err_sync;
          n_valid_sync++;
          printf("  [trial %3d] true=%.1f Hz  PSS+SSS=%.1f Hz  CP=%.1f Hz"
                 "  PSS_peak=%d dB  PSS_avg=%d dB\n",
                 trial, cfo_total, est_sync, est_cp,
                 ret.pss_peak_db, ret.pss_avg_db);

          /* MIB payload verification in initial-sync path */
          uint8_t ssb_idx_sync = 0;
          while (!((SSB_positions >> ssb_idx_sync) & 0x01)) ssb_idx_sync++;
          uint32_t xtra_byte_sync = nr_pbch_extra_byte_generation(
              frame, n_hf, ssb_idx_sync,
              gNB->gNB_config.ssb_table.ssb_subcarrier_offset.value,
              frame_parms->Lmax);
          nfapi_nr_dl_tti_ssb_pdu_rel15_t *pdu_sync = &ssb_pdu[ssb_idx_sync].ssb_pdu_rel15;
          int mib_ok = (ret.pbch_result.xtra_byte == xtra_byte_sync);
          for (int pi = 0; pi < 3; pi++)
            mib_ok += (ret.pbch_result.decoded_output[pi]
                       == ((pdu_sync->bchPayload >> (8 * pi)) & 0xff));
          if (mib_ok == 4) n_det_mib++;
          else n_errors_payload++;
        }
      }
      else {
        UE_nr_rxtx_proc_t proc={0};

        uint8_t ssb_index = 0;
        const int estimateSz = frame_parms->symbols_per_slot * frame_parms->ofdm_symbol_size;
        __attribute__((aligned(32))) struct complex16 dl_ch_estimates[frame_parms->nb_antennas_rx][estimateSz];
        __attribute__((
            aligned(32))) struct complex16 dl_ch_estimates_time[frame_parms->nb_antennas_rx][frame_parms->ofdm_symbol_size];
        while (!((SSB_positions >> ssb_index) & 0x01))
          ssb_index++; // to select the first transmitted ssb
        UE->symbol_offset = nr_get_ssb_start_symbol(frame_parms, ssb_index);

        int ssb_slot = (UE->symbol_offset/14)+(n_hf*(frame_parms->slots_per_frame>>1));
        proc.nr_slot_rx = ssb_slot;
        proc.gNB_id = 0;
        for (int i = UE->symbol_offset + 1; i < UE->symbol_offset + 4; i++) {
          nr_slot_fep(UE,
                      frame_parms,
                      proc.nr_slot_rx,
                      i % frame_parms->symbols_per_slot,
                      rxdataF,
                      link_type_dl,
                      0,
                      UE->common_vars.rxdata);

          nr_pbch_channel_estimation(&UE->frame_parms,
                                     &UE->SL_UE_PHY_PARAMS,
                                     estimateSz,
                                     dl_ch_estimates,
                                     dl_ch_estimates_time,
                                     &proc,
                                     i % frame_parms->symbols_per_slot,
                                     i - (UE->symbol_offset + 1),
                                     ssb_index % 8,
                                     n_hf,
                                     frame_parms->ssb_start_subcarrier,
                                     rxdataF,
                                     false,
                                     frame_parms->Nid_cell);
        }
        fapiPbch_t result;
        int ret_ssb_idx;
        int ret_symbol_offset;
        /* Run an initial decode to let nr_rx_pbch warm up internal state;
         * the result is superseded by the compensation loop below. */
        (void)nr_rx_pbch(UE,
                         &proc,
                         true,
                         estimateSz,
                         dl_ch_estimates,
                         frame_parms,
                         ssb_index % 8,
                         frame_parms->ssb_start_subcarrier,
                         Nid_cell,
                         &result,
                         &n_hf,
                         &ret_ssb_idx,
                         &ret_symbol_offset,
                         frame_parms->samples_per_frame_wCP,
                         rxdataF);

        /* ---- Iterative PBCH DMRS compensation loop ----
         * Iter 0   : decode with current (possibly CFO-impaired) rxdata
         * Iter 1..n: apply PBCH DMRS frequency estimate → rotate rxdata → re-decode
         * Terminates early if |pbch_ffo| < 0.5% of SCS (converged).            */
        double running_comp = 0.0;
        bool   pbch_ok      = false;
        fapiPbch_t final_result = {0};

        for (int comp_iter = 0; comp_iter <= n_comp_iter; comp_iter++) {
          /* Re-run slot FEP and PBCH channel estimation on current rxdata */
          for (int sym = UE->symbol_offset + 1; sym < UE->symbol_offset + 4; sym++) {
            nr_slot_fep(UE, frame_parms, proc.nr_slot_rx,
                        sym % frame_parms->symbols_per_slot,
                        rxdataF, link_type_dl, 0, UE->common_vars.rxdata);
            nr_pbch_channel_estimation(&UE->frame_parms, &UE->SL_UE_PHY_PARAMS,
                                       estimateSz, dl_ch_estimates, dl_ch_estimates_time,
                                       &proc, sym % frame_parms->symbols_per_slot,
                                       sym - (UE->symbol_offset + 1), ssb_index % 8,
                                       n_hf, frame_parms->ssb_start_subcarrier,
                                       rxdataF, false, frame_parms->Nid_cell);
          }

          fapiPbch_t cur_result = {0};
          int cur_ret = nr_rx_pbch(UE, &proc, true, estimateSz, dl_ch_estimates,
                                   frame_parms, ssb_index % 8, frame_parms->ssb_start_subcarrier,
                                   Nid_cell, &cur_result, &n_hf, &ret_ssb_idx,
                                   &ret_symbol_offset, frame_parms->samples_per_frame_wCP, rxdataF);

          if (cur_ret == 0) {
            pbch_ok     = true;
            final_result = cur_result;

            double pbch_ffo = nr_ue_pbch_freq_offset(frame_parms, estimateSz, dl_ch_estimates);

            if (comp_iter < n_comp_iter && fabs(pbch_ffo) > scs * 0.005) {
              /* Apply correction and continue */
              apply_freq_rotation(UE->common_vars.rxdata, frame_parms, pbch_ffo,
                                  frame_parms->samples_per_frame);
              running_comp += pbch_ffo;
              printf("  [trial %3d][comp_iter %d] applied=%.2f Hz  residual=%.2f Hz\n",
                     trial, comp_iter, pbch_ffo, pbch_ffo);
            } else {
              /* Converged or last iteration */
              cfo_est_sync[trial] = running_comp + pbch_ffo;
              sum_sync += cfo_est_sync[trial];
              double err_pbch = cfo_total - cfo_est_sync[trial];
              sum_sq_err_sync += err_pbch * err_pbch;
              n_valid_sync++;
              n_det_pbch++;
              printf("  [trial %3d] true=%.1f Hz  PBCH_est=%.1f Hz  CP=%.1f Hz"
                     "  comp_iters=%d  total_comp=%.1f Hz\n",
                     trial, cfo_total, cfo_est_sync[trial], est_cp, comp_iter, running_comp + pbch_ffo);
              break;
            }
          } else {
            cfo_est_sync[trial] = 0.0;
            break;
          }
        }

        if (!pbch_ok) {
          n_errors++;
        } else {
          uint32_t xtra_byte = nr_pbch_extra_byte_generation(frame, n_hf, ssb_index,
                                                             gNB->gNB_config.ssb_table.ssb_subcarrier_offset.value,
                                                             frame_parms->Lmax);
          int payload_ret = (final_result.xtra_byte == xtra_byte);
          nfapi_nr_dl_tti_ssb_pdu_rel15_t *pdu = &ssb_pdu[ssb_index].ssb_pdu_rel15;
          for (int pi = 0; pi < 3; pi++)
            payload_ret += (final_result.decoded_output[pi] == ((pdu->bchPayload >> (8 * pi)) & 0xff));
          if (payload_ret != 4) n_errors_payload++;
          else n_det_mib++;
        }
      }
    } //noise trials
    printf("SNR %f dB: trials %d  errors_crc %d  errors_payload %d\n",
           SNR, n_trials, n_errors, n_errors_payload);

    /* ---- CFO / Doppler Estimation Summary -------------------------------- */
    printf("  True static CFO:  %.2f Hz\n", cur_cfo);
    if (run_initial_sync)
      printf("  PSS estimator:    %s%s\n",
             nrUE_params.cfo_grid_search ? "coarse CFO grid search (Stage 1)" : "single-pass PSS correlation",
             nrUE_params.cfo_grid_search ? (nrUE_params.cfo_grid_search_bw_scs > 0 ? "" : " [+/-3xSCS default]") : "");
    if (doppler_hz != 0.0)
      printf("  Doppler step:     %.4f Hz/SSB  (total ramp %.2f Hz over %d trials)\n",
             doppler_hz, doppler_hz * (n_trials - 1), n_trials);

    /* PSS+SSS or PBCH estimator */
    if (n_valid_sync > 0) {
      const char *estimator_name = (UE->is_synchronized == 0) ? "PSS+SSS" : "PBCH-DMRS";
      printf("  %s estimator: mean=%.2f Hz  RMS_err=%.2f Hz  (%d/%d valid trials)\n",
             estimator_name,
             sum_sync / n_valid_sync,
             sqrt(sum_sq_err_sync / n_valid_sync),
             n_valid_sync, n_trials);
    }

    /* CP-based estimator (always available, no pilot knowledge required) */
    printf("  CP-based  estimator: mean=%.2f Hz  RMS_err=%.2f Hz  (all %d trials)\n",
           sum_cp / n_trials,
           sqrt(sum_sq_err_cp / n_trials),
           n_trials);

    /* Head-to-head: plain single-pass PSS estimator vs. coarse grid search,
     * same rxdata, same trials (only computed with -G). Lower RMS_err wins. */
    if (nrUE_params.cfo_grid_search) {
      printf("  PSS-plain estimator (single-pass, range +/-SCS): mean=%.2f Hz  RMS_err=%.2f Hz  (all %d trials, %d weak-peak)\n",
             sum_pss_plain / n_trials,
             sqrt(sum_sq_err_pss_plain / n_trials),
             n_trials, n_weak_pss_plain);
      printf("  PSS-grid  estimator (grid search, range set by -W, step set by -w=SCS/%d): mean=%.2f Hz  RMS_err=%.2f Hz  (all %d trials, %d weak-peak)\n",
             nrUE_params.cfo_grid_search_step_div > 0 ? nrUE_params.cfo_grid_search_step_div : 2,
             sum_pss_grid / n_trials,
             sqrt(sum_sq_err_pss_grid / n_trials),
             n_trials, n_weak_pss_grid);
      printf("  --> %s is estimating better at this operating point (lower RMS_err)\n",
             sqrt(sum_sq_err_pss_grid / n_trials) < sqrt(sum_sq_err_pss_plain / n_trials) ? "PSS-grid" : "PSS-plain");
    }

    /* Doppler regression across trials.
     * Model: f_est[k] = CFO + (doppler_hz × T_ssb_s) × k
     * Regression slope (Hz/trial) → Doppler frequency (Hz) via ÷ T_ssb_s. */
    if (doppler_hz != 0.0 && n_valid_sync >= 3) {
      double cfo_lr, slope_per_trial;
      linear_regression(cfo_est_sync, n_trials, &cfo_lr, &slope_per_trial);
      double doppler_est_hz = slope_per_trial / T_ssb_s; /* convert Hz/trial → Hz */
      double true_step = doppler_hz * T_ssb_s;           /* true Hz/trial */
      printf("  [Doppler regression over %d SSBs]\n", n_valid_sync);
      printf("    Static CFO est : %.2f Hz        (true %.2f Hz,  err %.2f Hz)\n",
             cfo_lr, cur_cfo, cfo_lr - cur_cfo);
      printf("    Slope (Hz/trial): %.4f          (true %.4f Hz/trial)\n",
             slope_per_trial, true_step);
      printf("    Doppler est    : %.2f Hz/s      (true %.2f Hz/s,  err %.2f Hz/s)\n",
             doppler_est_hz, doppler_hz, doppler_est_hz - doppler_hz);
    }
    if (doppler_hz == 0.0 && n_valid_sync >= 3) {
      /* Even without Doppler injection, show regression on CP estimates
       * to verify the estimator is stable across trials. */
      double cfo_lr_cp, slope_cp;
      linear_regression(cfo_est_cp, n_trials, &cfo_lr_cp, &slope_cp);
      printf("  [CP regression check] intercept=%.2f Hz  slope=%.4f Hz/trial (expect ~0)\n",
             cfo_lr_cp, slope_cp);
    }

    /* ---- Store this (SNR, CFO) point in the sweep results table --------- */
    if (n_sweep_pts < MAX_SWEEP_PTS) {
      double rmse_s = (n_valid_sync > 0) ? sqrt(sum_sq_err_sync / n_valid_sync) : -1.0;
      /* Plain vs. grid comparison RMSE, only computed when -G was passed (see
       * sum_pss_plain/sum_pss_grid accumulation above); -1 marks "not run". */
      double rmse_plain = nrUE_params.cfo_grid_search ? sqrt(sum_sq_err_pss_plain / n_trials) : -1.0;
      double rmse_grid  = nrUE_params.cfo_grid_search ? sqrt(sum_sq_err_pss_grid / n_trials) : -1.0;
      sweep_results[n_sweep_pts++] = (sweep_row_t){
        .snr_db    = SNR,
        .eps       = cur_cfo / scs,
        .cfo_hz    = cur_cfo,
        .p_pss     = (double)n_det_pss  / n_trials,
        .p_sss     = (double)n_det_sss  / n_trials,
        .p_pbch    = (double)n_det_pbch / n_trials,
        .p_mib     = (double)n_det_mib  / n_trials,
        .rmse_hz   = rmse_s,
        .rmse_norm = (rmse_s >= 0.0) ? rmse_s / scs : -1.0,
        .rmse_plain_hz = rmse_plain,
        .rmse_grid_hz  = rmse_grid,
      };
    }

    /* Stop the SNR sweep once the target error rate is met, unless the user
     * explicitly specified both SNR endpoints (snr1set) or a CFO sweep is
     * active — in those modes the caller wants every data point. */
    if (((float)n_errors/(float)n_trials <= target_error_rate) && (n_errors_payload==0)) {
      printf("PBCH test OK\n");
      ret_test = 0;
      if (!snr1set && eps_sweep_max == 0.0)
        break;
    }

    if (n_trials==1)
      break;

  } /* SNR loop */

  } /* CFO sweep loop */

  /* ---- Performance summary table --------------------------------------- */
  if (n_sweep_pts > 0) {
    printf("\n=== Performance Summary (%d measurement points) ===\n", n_sweep_pts);
    if (nrUE_params.cfo_grid_search)
      printf("(RMSE_plain/RMSE_grid: PSS-plain vs. PSS-grid comparison, from -G; -w=SCS/%d step, -W=%dxSCS width)\n",
             nrUE_params.cfo_grid_search_step_div > 0 ? nrUE_params.cfo_grid_search_step_div : 2,
             nrUE_params.cfo_grid_search_bw_scs > 0 ? nrUE_params.cfo_grid_search_bw_scs : 6);
    printf("%-8s %-10s %-10s %-7s %-7s %-7s %-7s %-10s %-10s %-12s %-12s\n",
           "SNR_dB", "eps", "CFO_Hz", "P_PSS", "P_SSS", "P_PBCH", "P_MIB",
           "RMSE_Hz", "RMSE_norm", "RMSE_plain", "RMSE_grid");
    printf("%-8s %-10s %-10s %-7s %-7s %-7s %-7s %-10s %-10s %-12s %-12s\n",
           "-------", "----------", "----------", "-------", "-------",
           "-------", "-------", "----------", "----------", "------------", "------------");
    for (int r = 0; r < n_sweep_pts; r++) {
      const sweep_row_t *row = &sweep_results[r];
      printf("%-8.2f %-10.4f %-10.1f %-7.4f %-7.4f %-7.4f %-7.4f %-10.2f %-10.5f %-12.2f %-12.2f\n",
             row->snr_db, row->eps, row->cfo_hz,
             row->p_pss, row->p_sss, row->p_pbch, row->p_mib,
             row->rmse_hz, row->rmse_norm,
             row->rmse_plain_hz, row->rmse_grid_hz);
    }
    printf("\n");
  }

  free(cfo_est_sync);
  free(cfo_est_cp);
  free(sweep_results);

  free_channel_desc_scm(gNB2UE);

  if (frame_type == TDD) {
    int nb_slots_to_set = (1 << mu) * NR_NUMBER_OF_SUBFRAMES_PER_FRAME;
    for (int i = 0; i < nb_slots_to_set; ++i)
      free(gNB->gNB_config.tdd_table.max_tdd_periodicity_list[i].max_num_of_symbol_per_slot_list);
    free(gNB->gNB_config.tdd_table.max_tdd_periodicity_list);
  }

  phy_free_nr_gNB(gNB);
  free(RC.gNB[0]);
  free(RC.gNB);

  term_nr_ue_signal(UE);
  free(UE);

  for (i=0; i<2; i++) {
    free(s_re[i]);
    free(s_im[i]);
    free(r_re[i]);
    free(r_im[i]);
    free(txdata[i]);
  }

  free(s_re);
  free(s_im);
  free(r_re);
  free(r_im);
  free(txdata);

  if (output_fd)
    fclose(output_fd);

  if (input_fd)
    fclose(input_fd);

  loader_reset();
  logTerm();

  return ret_test;

}
