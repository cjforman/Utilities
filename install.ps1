cd D:\projects\Utilities
python3 setup.py sdist
cp .\dist\utilities-1.01.tar.gz $env:USERPROFILE\Downloads\.
cd $env:USERPROFILE\Downloads
tar xvf Utilities-1.01.tar.gz
cd Utilities-1.01
python3 setup.py install
cd D:\projects\Utilities