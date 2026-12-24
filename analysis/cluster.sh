# Settings of your Slurm cluster. Do not commit your account name or address.
PARTITION=general               # partition to submit to
ACCOUNT=""                      # only if your cluster asks for --account
MAIL=""                         # address for a message when a stage ends or fails
MAX_RUNNING=200                 # array tasks running at once
SIM_TIME=12:00:00               # one simulation task
CHICKEN_TIME=1-00:00:00         # one trait
ENV_ROOT="$HOME/threshgen_env"  # where R, Beagle and the compilers are installed (about 3 GB)
