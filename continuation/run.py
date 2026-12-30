import subprocess,sys
subprocess.run([sys.executable,'continuation/compute.py',sys.argv[1]],check=True)
subprocess.run([sys.executable,'continuation/validate.py',sys.argv[1]],check=True)
