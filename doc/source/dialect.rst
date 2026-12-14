.. _dialects:

Dialects
========
:mod:`gffutils` borrows the idea of "dialects" from Python's :mod:`csv` module.
In this context, a dialect is a dictionary that specifies details about the
format. For GFF and GTF files, most variation in formatting occurs in the
attributes field (column 9), so currently :mod:`gffutils` dialects only
describe details in how the attributes are formatted.

The advantage to using dialects is that the lines that are imported into
a database can be exactly reconstructed after being retrieved from the
database.

While the `GFF3 specification <http://www.sequenceontology.org/gff3.shtml>`_
and `GTF specification <http://mblab.wustl.edu/GTF22.html>`_ documents make
recommendations about how files should be formatted, in practice there is wide
variation.  :mod:`gffutils` tries to accomodate real-world GFF and GTF files by
examining the first N lines of a file and figuring out what "dialect" the file
is using (N=10 by default, but can be changed with the `checklines` kwarg to
:func:`gffutils.create_db`).

The dialect is simply a dictionary of various attributes that have been
empirically found to differ among real-world files.   You can find the current
version of the dialect dictionary, which is used by default and mimics the GFF3
format, in :attr:`gffutils.constants.dialect`.

For example, some files have a trailing semicolon after the last attribute in
column 9.  In this case, the dialect would specify `dialect['trailing
semicolon'] = True`.

A GTF dialect might look like this::

    {'field separator': '; ',
     'fmt': 'gtf',
     'keyval separator': ' ',
     'leading semicolon': False,
     'multival separator': ',',
     'quoted GFF2 values': True,
     'repeated keys': False,
     'trailing semicolon': True,
     'semicolon_in_quotes': False}

In contrast, a GFF dialect might look like this::

    {'field separator': ';',
     'fmt': 'gff3',
     'keyval separator': '=',
     'leading semicolon': False,
     'multival separator': ',',
     'quoted GFF2 values': False,
     'repeated keys': False,
     'trailing semicolon': False,
     'semicolon_in_quotes': False}


As other real-world files are brought to the attention of the developers, it's
likely that more entries will be added to the dialect.

Quoting individual attributes
-----------------------------

If a file consistently quotes some attributes but leaves others unquoted,
supply a dialect with a ``quote overrides`` mapping. For example, to keep
``Target`` unquoted while quoting the other values::

    import gffutils
    from gffutils.helpers import infer_dialect

    attrs = 'ID="a";Target=foo 1 4;Name="n"'
    dialect = infer_dialect(attrs)
    dialect["quote overrides"] = {"Target": False}
    line = "chr1\t.\tmatch\t1\t4\t.\t+\t.\t" + attrs
    db = gffutils.create_db(line, ":memory:", from_string=True, dialect=dialect)
    assert str(db["a"]) == line

Use ``True`` to strip surrounding quotes on input and restore them on output.
Unlisted keys follow ``quoted GFF2 values``. Overrides also apply when reading
a file with ``FeatureDB.update()``. They are not inferred from text and cannot
preserve different quoting styles for the same key on different rows.
