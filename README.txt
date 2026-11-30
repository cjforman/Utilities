to install on PC:
./install.ps1  finds in %USERPROFILE%\AppData\Roaming\Python\Python39\site-packages\Utilities\__init__.py

Can alway 

import Utilities
print(Utilities.__file__) 

to find which version.

On MDBox

source activate vesiform
python setup.py install 

places utilities in:

/home/USER/.conda/envs/vesiform/lib/python3.9/site-packages/Utilities/__init__.py

Which is local to the conda install which is what you want!

Deleted v 1.1,  only using utilities 1.01

Stop making work for yourself