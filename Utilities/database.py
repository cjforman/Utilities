"""Database Class for connecting to sqlachemy
"""
import threading
import os
from sqlalchemy.ext.declarative import declarative_base 
from sqlalchemy import create_engine, Column, Integer, String
from sqlalchemy.orm import sessionmaker
from imaplib import ParseFlags

__all__ = ["Database"]

_schema_version = 1
verbose=False

Base = declarative_base()

class TableForTesting(Base):
    __tablename__ = "tbl_testingTable"
    id = Column(Integer, primary_key=True)
    name = Column(String)
    
    def __init__(self, name):
        self.name=name

class Database(object):
    """Database storage class

    The Database class handles the connection to the database. 
    
    It has functions to create new objects. The objects are persistent in the database and exist as
    soon as the Database class in connected to the database. If any value in the objects is changed,
    the changes are automatically persistent in the database (TODO: be careful, check commit transactions, ...)

    Database uses SQLAlchemy to connect to the database. Check the web page for available connectors. Unless
    you know better, the standard sqlite should be used. The database can be generated in memory (default) or
    written to a file if db is specified when creating the class.

    Parameters
    ----------
    db : string, optional
        filename of new or existing database to connect to.  
        default creates new database in memory.
    connect_string : string, optional
        connection string, default is sqlite database
    createdb : boolean, optional
        create database if not exists, default is true

    Attributes
    ----------
    engine : sqlalchemy database engine
    session : sqlalchemy session

    Examples
    --------

    """

    engine = None
    session = None
    connection = None
        
    def __init__(self, db=":memory:", connect_string='sqlite:///%s', createdb=True):

        if not os.path.isfile(db) or db == ":memory:":
            newfile = True
            if not createdb:
                raise IOError("createdb is False, but database does not exist (%s)" % db)
        else:
            newfile = False

        # set up the engine which will manage the backend connection to the database
        self.engine = create_engine(connect_string % db, echo=verbose)

        if not newfile and not self._is_valid_database():
            raise IOError("existing file (%s) is not a valid database." % db)
        
        # set up the tables and check the schema version
        if newfile:
            self._set_schema_version()
        self._check_schema_version()
        self._update_schema()

        # set up the session which will manage the frontend connection to the database
        Session = sessionmaker(bind=self.engine)
        self.session = Session()
        
        self.lock = threading.Lock()
        self.connection = self.engine.connect()

    def _is_valid_database(self):
        conn = self.engine.connect()
        result = True
        # if (<test Condition for valid table>):
        #    result = False
        conn.close()
        return result

    def _set_schema_version(self):
        conn = self.engine.connect()
        conn.execute("PRAGMA user_version = %d;"%_schema_version)
        conn.close()

    def _update_schema(self):
        conn = self.engine.connect()
        Base.metadata.create_all(bind=self.engine)
        conn.close()

    def _check_schema_version(self):
        conn = self.engine.connect()
        result=conn.execute("PRAGMA user_version;")
        schema = result.fetchone()[0]
        result.close()
        conn.close()
        if _schema_version != schema:
            raise IOError("database schema outdated, current (newest) version: "
                          "%d (%d)"%(schema, _schema_version))

    def add_record_to_test(self, name, commit=True):
        self.lock.acquire()
        self.session.add(TableForTesting(name))
        if commit:
            self.session.commit()
        self.lock.release()

    def check_test_record(self, name):
        return self.session.query(TableForTesting).filter_by(name=name).first()
    
    def check_all_test_records(self):
        return self.session.query(TableForTesting, TableForTesting.name).all()
    
    