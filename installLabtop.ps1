cd $env:USERPROFILE\Documents\Utilities
python setup.py sdist
cp .\dist\utilities-1.01.tar.gz $env:USERPROFILE\Downloads\.
cd $env:USERPROFILE\Downloads
tar xvf Utilities-1.01.tar.gz
cd Utilities-1.01
python setup.py install --user
cd $env:USERPROFILE\Documents\Utilities
