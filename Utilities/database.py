"""Database Class for connecting to sqlachemy
"""
import threading
import os
#from sqlalchemy.ext.declarative import declarative_base 
from sqlalchemy import create_engine, Column, Integer, MetaData, Table
from sqlalchemy.orm import sessionmaker, mapper


__all__ = ["Database"]

_schema_version = 1
verbose=False

#Base = declarative_base()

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
    metadata = None
        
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
        # if (<test Condition for valid database>):
        #    result = False
        conn.close()
        return result

    def _set_schema_version(self):
        conn = self.engine.connect()
        conn.execute("PRAGMA user_version = %d;"%_schema_version)
        conn.close()

    def _update_schema(self):
        conn = self.engine.connect()
        self.metadata = MetaData(bind=self.engine)
        self.metadata.create_all()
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

    def add_records_to_table(self, cls, fields, valuesArray, commit=True):
        ''' Creates an array of objects of class cls, and then populates the member variables
        of that class using the valuesArray. The names of the member variables are held in the fields
        list. The list of objects are then added to the database. 
        This allows completely arbitrary tables to be created at runtime.
        Obviously it is up to the user to ensure that the names in the fields list match the 
        class definition and the mapping to the database is all consistent. '''
        
        # create a list to store the instance of the record objects
        objList = []
        
        # for every record in valuesArray
        for values in valuesArray:
            # create a record object from the empty class
            obj = cls()
            
            # loop throught the fields and values in the records
            for field, value in zip(fields, values):
                # set the object attributes
                setattr(obj, field, value)
            # add object to list
            objList.append(obj)
        
        # grab the lock
        self.lock.acquire()
        
        # add all objects to database
        self.session.add_all(objList)
        
        # commit if requested (default is True)
        if commit:
            self.session.commit()
        
        # release the lock
        self.lock.release()

    def make_Table(self, cls, name, primary_id, columnNames, columnTypes):
        ''' Creates a table object in the metadata which is then mapped to the class cls,
        allowing record objects to be created using that class.  The list of column Names and column Types must be
        the same length. The types can be either Integer, Float, String or pickleType'''
        if len(columnNames)==len(columnTypes):
            t = Table( name,
                       self.metadata,
                       Column(primary_id, Integer, primary_key=True),
                       *(Column(name, colType) for name, colType in zip(columnNames, columnTypes)))
            self.metadata.create_all()
            mapper(cls, t)
        else:
            raise Exception("Number of column names does not match number of column types.")
