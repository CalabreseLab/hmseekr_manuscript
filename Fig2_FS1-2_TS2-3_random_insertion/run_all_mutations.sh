

#################### k4

module load python/3.12.1

sbatch -p general --time=1-0 --mem=96g --wrap="python pmutate_wt_recovery.py"

sbatch -p general --time=1-0 --mem=96g --wrap="python pmutate_mut10_recovery.py"

sbatch -p general --time=1-0 --mem=96g --wrap="python pmutate_mut20_recovery.py"

sbatch -p general --time=1-0 --mem=96g --wrap="python pmutate_mut30_recovery.py"

sbatch -p general --time=1-0 --mem=96g --wrap="python pmutate_mut40_recovery.py"

sbatch -p general --time=1-0 --mem=96g --wrap="python pmutate_mut50_recovery.py"


sbatch -p general --time=1-0 --mem=96g --wrap="python rearrange_recovery.py"

sbatch -p general --time=1-0 --mem=96g --wrap="python indel_recovery_30.py"



#################### k5


module load python/3.12.1

sbatch -p general --time=1-0 --mem=96g --wrap="python pmutate_wt_recovery.py"

sbatch -p general --time=1-0 --mem=96g --wrap="python pmutate_mut10_recovery.py"

sbatch -p general --time=1-0 --mem=96g --wrap="python pmutate_mut20_recovery.py"

sbatch -p general --time=1-0 --mem=96g --wrap="python pmutate_mut30_recovery.py"

sbatch -p general --time=1-0 --mem=96g --wrap="python pmutate_mut40_recovery.py"

sbatch -p general --time=1-0 --mem=96g --wrap="python pmutate_mut50_recovery.py"



sbatch -p general --time=1-0 --mem=96g --wrap="python rearrange_recovery.py"

sbatch -p general --time=1-0 --mem=96g --wrap="python indel_recovery_30.py"

#################### k6


module load python/3.12.1

sbatch -p general --time=1-0 --mem=96g --wrap="python pmutate_wt_recovery.py"

sbatch -p general --time=1-0 --mem=96g --wrap="python pmutate_mut10_recovery.py"

sbatch -p general --time=1-0 --mem=96g --wrap="python pmutate_mut20_recovery.py"

sbatch -p general --time=1-0 --mem=96g --wrap="python pmutate_mut30_recovery.py"

sbatch -p general --time=1-0 --mem=96g --wrap="python pmutate_mut40_recovery.py"

sbatch -p general --time=1-0 --mem=96g --wrap="python pmutate_mut50_recovery.py"



sbatch -p general --time=1-0 --mem=96g --wrap="python rearrange_recovery.py"

sbatch -p general --time=1-0 --mem=96g --wrap="python indel_recovery_30.py"

################ qTnT

module load python/3.12.1

sbatch -p general --time=2-0 --mem=96g --wrap="python pmutate_mut_recovery_k6_qtnt.py"


############### SEEKR

module load python/3.12.1

sbatch -p general --time=1-0 --mem=96g --wrap="python pmutate_mut_recovery_SEEKR.py"

