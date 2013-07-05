package au.edu.uq.imb.memesuite.db;

import au.edu.uq.imb.memesuite.util.SemanticVersion;

public final class SQL {
  // DB version queries
  /** the version of the database schema */
  public static final SemanticVersion SCHEMA_VERSION = new SemanticVersion(1, 0, 0);
  /** Set the database version */
  public static final String DECLARE_VERSION =
    "PRAGMA user_version = '" + SCHEMA_VERSION + "'";
  /** Get the database schema version */
  public static final String QUERY_VERSION =
    "PRAGMA user_version";
  // DROP tables
  /** Drop the table of categories if it exists */
  public static final String DROP_TBL_CATEGORY = 
    "DROP TABLE IF EXISTS tlbCategory";
  /** Drop the table of listings if it exists */
  public static final String DROP_TBL_LISTING = 
    "DROP TABLE IF EXISTS tblListing";
  /** Drop the table of motif files if it exists */
  public static final String DROP_TBL_MOTIF_FILE = 
    "DROP TABLE IF EXISTS tblMotifFile";
  /** Drop the table that links motif files to listings */
  public static final String DROP_TBL_LISTING_MOTIF =
    "DROP TABLE IF EXISTS tblListingMotif";
  /** Drop the table of sequence files if it exists */
  public static final String DROP_TBL_SEQUENCE_FILE =
    "DROP TABLE IF EXISTS tblSequenceFile";
  // CREATE tables
  /** Create a table to store categories. */
  public static final String CREATE_TBL_CATEGORY = 
    "CREATE TABLE tblCategory (\n" +
    "  id INTEGER PRIMARY KEY,\n" +
    "  name TEXT UNIQUE NOT NULL\n" +
    ")";
  /** Create a table to store listings.
   * The value isShort is a boolean (1|0) and is always
   * true (1) for motifs and gomo dbs.
   * The bitset used for allowedAlphabets defines
   * 1 = RNA, 2 = DNA and 4 = Protein.
   * Currently motifs and gomo dbs are always DNA.
   */
  public static final String CREATE_TBL_LISTING = 
    "CREATE TABLE tblListing (\n" +
    "  id INTEGER PRIMARY KEY,\n" +
    "  categoryId INTEGER NOT NULL REFERENCES tblCategory (id),\n" +
    "  name TEXT NOT NULL,\n" +
    "  description TEXT NOT NULL,\n" +
    "  isShort INTEGER NOT NULL,\n" +
    "  allowedAlphabets INTEGER NOT NULL CHECK\n" +
    "      (allowedAlphabets > 0 AND allowedAlphabets < 8),\n" +
    "  UNIQUE (categoryId, name)\n" +
    ")";
  /** Create a table to store information about a motif file */
  public static final String CREATE_TBL_MOTIF_FILE =
    "CREATE TABLE tblMotifFile (\n" +
    "  id INTEGER PRIMARY KEY,\n" +
    "  fileName TEXT UNIQUE NOT NULL,\n" +
    "  alphabet INTEGER NOT NULL CHECK (alphabet IN (1, 2, 4)),\n" +
    "  motifCount INTEGER NOT NULL,\n" +
    "  totalCols INTEGER NOT NULL,\n" +
    "  minCols INTEGER NOT NULL,\n" +
    "  maxCols INTEGER NOT NULL,\n" +
    "  avgCols REAL NOT NULL,\n" +
    "  stdDCols REAL NOT NULL\n" +
    ")";
  /** Create a table to store the links between a listing and a motif file */
  public static final String CREATE_TBL_LISTING_MOTIF =
    "CREATE TABLE tblListingMotif (\n" +
    "  listingId INTEGER NOT NULL REFERENCES tblListing (id),\n" +
    "  motifFileId INTEGER NOT NULL REFERENCES tblMotifFile (id),\n" +
    "  PRIMARY KEY (listingId, motifFileId)\n" +
    ")";
  /** Create a table to store information about a sequence file */
  public static final String CREATE_TBL_SEQUENCE_FILE =
    "CREATE TABLE tblSequenceFile (\n" +
    "  id INTEGER PRIMARY KEY,\n" +
    "  retriever INTEGER NOT NULL,\n" +
    "  listingId INTEGER NOT NULL REFERENCES tblListing (id),\n" +
    "  alphabet INTEGER NOT NULL CHECK (alphabet IN (1, 2, 4)),\n" +
    "  edition INTEGER NOT NULL,\n" +
    "  version TEXT NOT NULL,\n" +
    "  fileSeq TEXT UNIQUE NOT NULL,\n" +
    "  fileBg TEXT UNIQUE NOT NULL,\n" +
    "  sequenceCount INTEGER NOT NULL,\n" +
    "  totalLen INTEGER NOT NULL,\n" +
    "  minLen INTEGER NOT NULL,\n" +
    "  maxLen INTEGER NOT NULL,\n" +
    "  avgLen REAL NOT NULL,\n" +
    "  stdDLen REAL NOT NULL,\n" +
    "  UNIQUE (listingId, alphabet, edition)\n" +
    ")";

  // INSERT rows
  /** Insert a row describing a category */
  public static final String INSERT_CATEGORY =
    "INSERT INTO tblCategory (name) VALUES (?)";
  /** Insert a row describing a listing */
  public static final String INSERT_LISTING = 
    "INSERT INTO tblListing\n" +
    "    (categoryId, name, description, isShort, allowedAlphabets)\n" +
    "    VALUES (?, ?, ?, ?, ?)";
  /** Insert a row describing a motif file */
  public static final String INSERT_MOTIF_FILE =
    "INSERT INTO tblMotifFile\n" +
    "    (fileName, alphabet, motifCount, totalCols,\n" + 
    "        minCols, maxCols, avgCols, stdDCols)\n" +
    "    VALUES (?, ?, ?, ?, ?, ?, ?, ?)";
  /** Insert a row linking a motif file to a motif listing */
  public static final String INSERT_LISTING_MOTIF =
    "INSERT INTO tblListingMotif\n" +
    "    (listingId, motifFileId)\n" +
    "    VALUES (?, ?)";
  // SELECT things
  /** Select all categories */
  public static final String SELECT_CATEGORIES =
    "SELECT id, name FROM tblCategory";
  /** Select listings of a category */
  public static final String SELECT_LISTINGS_OF_CATEGORY =
    "SELECT id, name, description\n" +
    "    FROM tblListing where categoryId = ? AND (allowedAlphabets & ?) != 0";
  /** Select listings of a category filtering by alphabet */
  public static final String SELECT_LISTINGS_OF_CATEGORY2 =
    "SELECT id, name, description\n" +
    "    FROM tblListing where categoryId = ? AND isShort != 0 AND (allowedAlphabets & ?) != 0";
  public static final String SELECT_LISTING =
    "SELECT name, description\n" +
    "    FROM tblListing where id = ?";
  /** select motifs of a listing */
  public static final String SELECT_MOTIFS_OF_LISTING =
    "SELECT m.id, m.fileName, m.alphabet, m.motifCount, m.totalCols,\n" +
    "    m.minCols, m.maxCols, m.avgCols, m.stdDCols\n" +
    "    FROM tblMotifFile AS m INNER JOIN tblListingMotif AS l\n" +
    "    ON m.id = l.motifFileId\n" +
    "    WHERE l.listingId = ?";
  public static final String SELECT_MOTIF_FILE_ID = 
    "SELECT id FROM tblMotifFile WHERE fileName = ?";

  /* Only used for an existance check currently */
  public static final String SELECT_SEQUENCE_FILE_BY_INFO =
      "SELECT c.id, l.id, s.id\n" +
      "    FROM tblSequenceFile as s\n" +
      "    INNER JOIN tblListing AS l ON s.listingId = l.id\n" +
      "    INNER JOIN tblCategory AS c ON l.categoryId = c.id\n" +
      "    WHERE c.name = ? AND l.name = ? AND s.alphabet & ? != 0 AND s.edition = ?";

  private SQL() {}
}
