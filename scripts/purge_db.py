#!/usr/bin/env python

"""
This script purges redundant editions of sequence databases.
Run this script in the fasta_databases directory.
Set the value of min_edtions, and the alphabet for the sequences
to be purged.

The script will delete all editions of the sequence database
except the min_editions most recent ones.
"""

import os
import sqlite3

def get_list_of_databases_with_excess_editions(conn, alphabet, min_editions):

    cur = conn.cursor()
    cur.execute(
      """
        select 
          tblListing.id, 
          name,
          alphabet,
          count(edition)
        from 
          tblListing left join tblSequenceFile 
        where tblListing.id = tblSequenceFile.listingId and tblSequenceFile.alphabet = %d
        group by tblListing.id 
        having count(edition) > %s
        order by count(edition)
        """ % (alphabet, min_editions)
    )
    return cur.fetchall()

def count_edtions_of_database(conn, database_id, alphabet):
    cur = conn.cursor()
    cur.execute(
        """
            select count(edition)
            from tblSequenceFile
            where tblSequenceFile.listingId = %d 
            and alphabet = %d
        """ % (database_id, alphabet)
    )
    row = cur.fetchone()
    return int(row[0])

def purge_old_editions(conn, database_id, alphabet, min_editions):

        cur = conn.cursor()
        cur.execute(
            """
            select id, edition, fileSeq, fileBg, alphabet
            from tblSequenceFile
            where listingId=:database_id and alphabet=:alphabet
            order by edition
            """,
            {"database_id" : database_id, "alphabet" : alphabet}
        )
        sequence_file_rows = cur.fetchall()
        cutoff = len(sequence_file_rows) - min_editions
        assert cutoff > 0
        print "Deleting %d editions" % (cutoff)
        for sequence_file_row in sequence_file_rows[0:cutoff]:
            id = sequence_file_row[0]
            edition = sequence_file_row[1]
            sequence_filename = sequence_file_row[2]
            background_filename = sequence_file_row[3]
            print "Deleting sequence file %s" % sequence_filename
            try:
                os.remove(sequence_filename)
            except:
                print "Unable to delete sequence file %s" % (sequence_filename)
            print "Deleting background file %s" % background_filename
            try:
                os.remove(sequence_file_row[3])
            except:
                print "Unable to delete background file file %s" % (background_filename)
            print "Deleting tblSequenceFile record %d" % id 
            cur.execute(
                """
                    delete from tblSequenceFile
                    where id = %d
                """ % (id)
            )

alphabet = 4 # 2 = DNA, 4 = AA
min_editions = 5
conn = sqlite3.connect('fasta_db.sqlite')

listing_rows = get_list_of_databases_with_excess_editions(conn, alphabet, min_editions)

if len(listing_rows) > 0:
    for listing_row in listing_rows:
        listing_id = listing_row[0]
        listing_name = listing_row[1]
        listing_alphabet = listing_row[2]
        listing_count = listing_row[3]
        print "Listing %d, alphabet %d named %s, has %d editions" % (
            listing_id, listing_alphabet, listing_name, listing_count
        )
        purge_old_editions(conn, listing_id, alphabet, min_editions)
        num_editions =  count_edtions_of_database(conn, listing_id, alphabet)
        print "%s alphabet %d now has %d editions" % (listing_name, alphabet, num_editions)
    conn.commit()
else:
    print "No databases with execess editions found!"
conn.close()
