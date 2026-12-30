typedef struct {
  El atoms[104];
  double atom_obm_gam[104], atom_obm_s1c_scale[104];
  double eeqbc_chi[103];
  double eeqbc_eta[103];
  double eeqbc_rad[103];
  double eeqbc_kcnchi[103];
  double eeqbc_kqchi[103];
  double eeqbc_cap[103];
  double eeqbc_cov_radii[103];
  double eeqbc_avg_cn[103];
  double eeqbc_rvdw_scale[103];
  double pauling_en[103];
  double rcov_basis_cn[103];
  double onecx[103][10];
  double spin_w0[103][10];
  int obm_selector, obm_ci_solver, obm_two_body;
  double obm_ax;
  double obm_etemp;
  double obm_etemp_retry;
  double obm_s1c_scale;
  double obm_gamma_scale;
  double hamiltonian_xtb_cn_exp;
  double hamiltonian_xtb_basis_cn_exp;
  double hamiltonian_xtb_cn_cutoff;
  double hamiltonian_xtb_aniso_exp;
  double hamiltonian_xtb_aniso_en;
  double hamiltonian_xtb_shell_kss;
  double hamiltonian_xtb_shell_kpp;
  double hamiltonian_xtb_shell_kdd;
  double hamiltonian_xtb_shell_kff;
  double hamiltonian_xtb_shell_kdf;
  double charge_eeqbc_kcn;
  double charge_eeqbc_norm_exp;
  double charge_eeqbc_en_norm;
  double charge_eeqbc_kbc;
  double charge_eeqbc_kcnrad;
  double electrostatics_split_slope;
  double electrostatics_split_offset;
  double electrostatics_hubbard_exp;
  double electrostatics_k3_texp;
  double electrostatics_k3_onsite;
  double electrostatics_k3_offsite;
  double electrostatics_ksh3[4];
  double electrostatics_ksh4[4];
  double electrostatics_k4_fallback;
  double exchange_frscale;
  double exchange_omega;
  double exchange_lrscale;
  double exchange_hubbard_exp;
  double exchange_hubbard_exp_r0;
  double exchange_gexp;
  double exchange_ondiag;
  double exchange_frscale_onsite;
  double exchange_offdiag[4];
  double exchange_kq[4];
  double repulsion_kexp;
  double repulsion_k2;
  double repulsion_k2light;
  double repulsion_k3;
  double repulsion_k4;
  double repulsion_alpha_short;
  double repulsion_kexp_short;
  double repulsion_k_s;
  double repulsion_cutoff;
  double aes_aes_kdmp[4];
  double aes_aes_kexp[4];
  double dispersion_d4_s6;
  double dispersion_d4_s9;
  double dispersion_d4_a1;
  double dispersion_d4_a2;
  double dispersion_d4_steepness;
  double dispersion_d4_cn_exp;
  double dispersion_d4_cn_cutoff;
  double dispersion_d4_cutoff;
  double dispersion_d4_atm_cutoff;
} Parameters;
extern _Thread_local const Parameters *gx_current;
#define elem (gx_current->atoms)
#define EEQBC_CHI (gx_current->eeqbc_chi)
#define EEQBC_ETA (gx_current->eeqbc_eta)
#define EEQBC_RAD (gx_current->eeqbc_rad)
#define EEQBC_KCNCHI (gx_current->eeqbc_kcnchi)
#define EEQBC_KQCHI (gx_current->eeqbc_kqchi)
#define EEQBC_CAP (gx_current->eeqbc_cap)
#define EEQBC_COV_RADII (gx_current->eeqbc_cov_radii)
#define EEQBC_AVG_CN (gx_current->eeqbc_avg_cn)
#define EEQBC_RVDW_SCALE (gx_current->eeqbc_rvdw_scale)
#define PAULING_EN (gx_current->pauling_en)
#define RCOV_BASIS_CN (gx_current->rcov_basis_cn)
#define ONECX (gx_current->onecx)
#define SPIN_W0 (gx_current->spin_w0)
#define GXTB_CN_EXP (gx_current->hamiltonian_xtb_cn_exp)
#define BASIS_CN_EXP (gx_current->hamiltonian_xtb_basis_cn_exp)
#define CN_CUTOFF (gx_current->hamiltonian_xtb_cn_cutoff)
#define H0_ANISO_EXP (gx_current->hamiltonian_xtb_aniso_exp)
#define H0_ANISO_EN (gx_current->hamiltonian_xtb_aniso_en)
#define H0_KSS (gx_current->hamiltonian_xtb_shell_kss)
#define H0_KPP (gx_current->hamiltonian_xtb_shell_kpp)
#define H0_KDD (gx_current->hamiltonian_xtb_shell_kdd)
#define H0_KFF (gx_current->hamiltonian_xtb_shell_kff)
#define H0_KDF (gx_current->hamiltonian_xtb_shell_kdf)
#define EEQ_KCN (gx_current->charge_eeqbc_kcn)
#define EEQ_NORM_EXP (gx_current->charge_eeqbc_norm_exp)
#define EEQ_EN_NORM (gx_current->charge_eeqbc_en_norm)
#define EEQ_KBC (gx_current->charge_eeqbc_kbc)
#define EEQ_KCNRAD (gx_current->charge_eeqbc_kcnrad)
#define SPLIT_SLOPE (gx_current->electrostatics_split_slope)
#define SPLIT_OFFSET (gx_current->electrostatics_split_offset)
#define HUBBARD_EXP (gx_current->electrostatics_hubbard_exp)
#define K3_TEXP (gx_current->electrostatics_k3_texp)
#define K3_ONSITE (gx_current->electrostatics_k3_onsite)
#define K3_OFFSITE (gx_current->electrostatics_k3_offsite)
#define KSH3 (gx_current->electrostatics_ksh3)
#define KSH4 (gx_current->electrostatics_ksh4)
#define K4_FALLBACK (gx_current->electrostatics_k4_fallback)
#define EX_FRSCALE (gx_current->exchange_frscale)
#define EX_OMEGA (gx_current->exchange_omega)
#define EX_LRSCALE (gx_current->exchange_lrscale)
#define EX_HUBBARD_EXP (gx_current->exchange_hubbard_exp)
#define EX_HUBBARD_EXP_R0 (gx_current->exchange_hubbard_exp_r0)
#define EX_GEXP (gx_current->exchange_gexp)
#define EX_ONDIAG (gx_current->exchange_ondiag)
#define EX_FRSCALE_ONSITE (gx_current->exchange_frscale_onsite)
#define ex_offdiag (gx_current->exchange_offdiag)
#define ex_kq (gx_current->exchange_kq)
#define REP_KEXP (gx_current->repulsion_kexp)
#define REP_K2 (gx_current->repulsion_k2)
#define REP_K2LIGHT (gx_current->repulsion_k2light)
#define REP_K3 (gx_current->repulsion_k3)
#define REP_K4 (gx_current->repulsion_k4)
#define REP_ALPHA_SHORT (gx_current->repulsion_alpha_short)
#define REP_KEXP_SHORT (gx_current->repulsion_kexp_short)
#define REP_K_S (gx_current->repulsion_k_s)
#define REP_CUTOFF (gx_current->repulsion_cutoff)
#define AES_KDMP (gx_current->aes_aes_kdmp)
#define AES_KEXP (gx_current->aes_aes_kexp)
#define D4_S6 (gx_current->dispersion_d4_s6)
#define D4_S9 (gx_current->dispersion_d4_s9)
#define D4_A1 (gx_current->dispersion_d4_a1)
#define D4_A2 (gx_current->dispersion_d4_a2)
#define D4_STEEPNESS (gx_current->dispersion_d4_steepness)
#define D4_CN_EXP (gx_current->dispersion_d4_cn_exp)
#define D4_CN_CUTOFF (gx_current->dispersion_d4_cn_cutoff)
#define D4_CUTOFF (gx_current->dispersion_d4_cutoff)
#define D4_ATM_CUTOFF (gx_current->dispersion_d4_atm_cutoff)
