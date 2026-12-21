# --- General settings
jorekmodel="199"
description="Tearing mode, circular plasma, model$jorekmodel, n_tor=3, hybrid parallel heat conduction (hybrid_par)."
mpitasks=2
binaries="jorek_model${jorekmodel}_3"
binaries_initial=""
requiredfiles="input"
extra_remote_files=""


# --- Compile the code for the test case
function compile_jorek () {
  ./util/config.sh model=$jorekmodel n_tor=3 n_coord_tor=1 l_pol_domm=0 n_plane=4 n_period=1 n_coord_period=1 || exit 1
  make $compilopt $debugoptions jorek_model${jorekmodel}                                                      || exit 1
  mv jorek_model${jorekmodel} jorek_model${jorekmodel}_3                                                      || exit 1
}


# --- Initial run only required when preparing or updating the test case
function initial_run () {
  ${codedir}/util/setinput.sh input restart=.f. nstep_n=30 tstep_n=3000.             || exit 1
  $MPIRUN $mpitasks ./jorek_model${jorekmodel}_3 < input | tee logfile_initial       || exit 1
}


# --- Carry out the test case
function restart_run () {
  ${codedir}/util/setinput.sh input restart=.t. nstep_n=1 tstep_n=3000. nout=1       || exit 1
  $MPIRUN $mpitasks ./jorek_model${jorekmodel}_3 < input | tee logfile               || exit 1
}


# --- Compare the results of the test case to the reference solution
function compare_results () {
  compare_results_generic 1.e-12                                                     || exit 1
}
