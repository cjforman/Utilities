"""Database Class for connecting to sqlachemy
"""
import threading
import os
import numpy as np

from sqlalchemy import create_engine 
from sqlalchemy.orm import sessionmaker
from sqlalchemy import Column, Integer, Float, PickleType, String
from sqlalchemy.orm import deferred
from sqlalchemy.ext.declarative import declarative_base

__all__ = ["Database"]

_schema_version = 1
verbose=False

Base = declarative_base()

def _compare_properties(prop, v2):
    v1 = prop.value()
    try:
        return bool(v1 == v2)
    except Exception:
        pass
    
    try:
        # see if they are numpy arrays
        return np.all(v1 == v2)
    except:
        pass
    
    print("warning, could not compare value", v2, "with", v1)
    return False

class SystemProperty(Base):
    """table to hold general system properties 
    
    The properties can be stored as integers, floats, strings, or a pickled object.
    Only one of the property value types should be set for each property.
    """
    __tablename__ = "tbl_system_property"
    _id = Column(Integer, primary_key=True)

    property_name = Column(String)
    int_value = Column(Integer)
    float_value = Column(Float)
    string_value = Column(String)
    pickle_value = deferred(Column(PickleType))

    def __init__(self, property_name):
        self.property_name = property_name
        
    def name(self):
        return self.property_name
    
    def _values(self):
        """return a dictionary of the values that are not None"""
        values = dict(int_value=self.int_value, float_value=self.float_value, 
                      string_value=self.string_value, pickle_value=self.pickle_value)
        values = dict([(k,v) for k,v in values.iteritems() if v is not None])
        return values
    
    def value(self):
        """return the property value"""
        actual_values = [v for v in self._values().values() if v is not None]
        if len(actual_values) == 1:
            return actual_values[0]
        elif len(actual_values) == 0:
            return None
        elif len(actual_values) > 1:
            print("SystemProperty: multiple property values are set")
            return actual_values
        return None
    
    def item(self):
        """return a tuple of (name, value)"""
        return self.name(), self.value()

class Database(object):
    """Database storage class

    The Database class handles the connection to the database. It has functions to create new objects. 
    The objects are persistent in the database and exist as
    soon as the Database class in connected to the database. If any value in the objects is changed,
    the changes are automatically persistent in the database (TODO: be careful, check commit transactions, ...)

    Database uses SQLAlchemy to connect to the database. Check the web page for available connectors. Unless
    you know better, the standard sqlite should be used. The database can be generated in memory (default) or
    written to a file if db is specified when creating the class.

    Parameters
    ----------
    db : string, optional
        filename of new or existing database to connect to.  default creates
        new database in memory.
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

    >>> from utilities import Database
    >>> db = Database(db="test.db")
    >>> property_names = np.random.random(10)
    >>> for property_name in property_names:
    >>>     a.add_property(property_name, np.random.random(10))
    >>>
    >>> for property_name in property_names:
    >>>     property = a.get_property(property_name)
    >>>     print property.value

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
#         self._check_schema_version_and_create_tables(newfile)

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

    
    def get_property(self, property_name):
        
        """return the property with a given name"""
        candidates = self.session.query(SystemProperty).\
            filter(SystemProperty.property_name == property_name)
        return candidates.first()


    def properties(self, as_dict=False):
        query = self.session.query(SystemProperty)
        if as_dict:
            return dict([p.item() for p in query])
        else:
            return query.all()


    def add_property(self, name, value, dtype=None, commit=True, overwrite=True):
        """add a system property to the database
        
        Parameters
        ----------
        name : string
            the name of the property
        value : object
            the value of the property
        dtype : string
            the datatype of the property.  This can be "int", "float", 
            "string", "pickle", or None.  If None, the datatype will be
            automatically determined.
        
        This could anything. The properties can be stored as integers, floats, 
        strings, or a pickled object.  Only one of the property value types 
        should be set for each property.
        
        For a value of type "pickle", pass the object you want pickled, not 
        the pickled object.  We will do the pickling and unpickling for you.

        """
        new = self.get_property(name)
        if new is None:
            new = SystemProperty(name)
        else:
            # the database already has a property with this name, Try to determine if they are the same             
            same = _compare_properties(new, value)
            if not same:
                if not overwrite:
                    raise RuntimeError("property %s already exists and the value %s does not compare equal to the new value." % (new.item(), value))
                print("warning: overwriting old property", new.item())

        if dtype is None:
            # try to determine type of the value
            if isinstance(value, int):
                dtype = "int"
            elif isinstance(value, float):
                dtype = "float"
            elif isinstance(value, str):
                dtype = "string"
            else:
                dtype = "pickle"
        
        if dtype == "string":
            new.string_value = value
        elif dtype == "int":
            new.int_value = value
        elif dtype == "float":
            new.float_value = value
        elif dtype == "pickle":
            new.pickle_value = value
        else:
            raise ValueError('dtype must be one of "int", "float", "string", "pickle", or None')
            
        self.session.add(new)
        if commit:
            self.session.commit()
        return new
    
    def add_properties(self, properties, overwrite=True):
        """add multiple properties from a dictionary
        
        properties : dict
            a dictionary of (name, value) pairs.  The data type of the value
            will be determined automatically
        """
        for name, value in properties.iteritems():
            self.add_property(name, value, commit=True, overwrite=overwrite)