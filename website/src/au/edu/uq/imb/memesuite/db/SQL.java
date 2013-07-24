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
  /** Create a table to store listings. */
  public static final String CREATE_TBL_LISTING = 
    "CREATE TABLE tblListing (\n" +
    "  id INTEGER PRIMARY KEY,\n" +
    "  categoryId INTEGER NOT NULL REFERENCES tblCategory (id),\n" +
    "  name TEXT NOT NULL,\n" +
    "  description TEXT NOT NULL,\n" +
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
    "  description TEXT NOT NULL,\n" +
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
  //
  public static final String IS_SEQUENCE_DB =
      "SELECT name FROM sqlite_master\n" +
      "WHERE type='table' AND name='tblSequenceFile'";
  public static final String IS_MOTIF_DB =
      "SELECT name FROM sqlite_master\n" +
      "WHERE type='table' AND name='tblMotifFile'";

  // INSERT rows
  /** Insert a row describing a category */
  public static final String INSERT_CATEGORY =
    "INSERT INTO tblCategory (name) VALUES (?)";
  /** Insert a row describing a listing */
  public static final String INSERT_LISTING = 
    "INSERT INTO tblListing\n" +
    "    (categoryId, name, description)\n" +
    "    VALUES (?, ?, ?)";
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
  public static final String INSERT_SEQUENCE_FILE =
    "INSERT INTO tblSequenceFile\n" +
    "    (retriever, listingId, alphabet, edition, version, description,\n" +
    "        fileSeq, fileBg, sequenceCount, totalLen, minLen, maxLen,\n" +
    "        avgLen, stdDLen)\n" +
    "    VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)";

  // SELECT things
  /** Select all categories */
  public static final String SELECT_CATEGORIES =
    "SELECT id, name FROM tblCategory";
  public static final String SELECT_CATEGORY_BY_NAME =
     "SELECT id FROM tblCategory WHERE name = ?";
  /** Select listings of a sequence category */
  public static final String SELECT_LISTINGS_OF_CATEGORY =
      "SELECT id, name, description FROM tblListing WHERE categoryId = ?";
  /** Select listings of a motif category */
  public static final String SELECT_MOTIF_LISTINGS_OF_CATEGORY =
    "SELECT DISTINCT l.id, l.name, l.description\n" +
    "    FROM tblListing AS l\n" +
    "    INNER JOIN tblListingMotif AS lm ON l.id = lm.listingId\n" +
    "    INNER JOIN tblMotifFile AS m ON m.id = lm.motifFileId\n" +
    "    WHERE l.categoryId = ? AND (m.alphabet & ?) != 0";
  /** Select listings of a sequence category */
  public static final String SELECT_SEQUENCE_LISTINGS_OF_CATEGORY =
    "SELECT DISTINCT l.id, l.name, l.description\n" +
    "    FROM tblListing AS l\n" +
    "    INNER JOIN tblSequenceFile as s ON l.id = s.listingId\n" +
    "    WHERE l.categoryId = ? AND (s.alphabet & ?) != 0 AND (NOT ? OR s.maxLen < 1000)";
  public static final String SELECT_LISTING =
    "SELECT name, description\n" +
    "    FROM tblListing where id = ?";
  public static final String SELECT_LISTING_BY_NAME =
    "SELECT id, name, description\n" +
    "    FROM tblListing where categoryId = ? AND name = ?";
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
  /* Used when we only want the latest  */
  public static final String SELECT_SEQUENCE_FILES_BY_INFO_NEWER =
      "SELECT c.id, l.id, s.id\n" +
      "    FROM tblSequenceFile as s\n" +
      "    INNER JOIN tblListing AS l ON s.listingId = l.id\n" +
      "    INNER JOIN tblCategory AS c ON l.categoryId = c.id\n" +
      "    WHERE c.name = ? AND l.name = ? AND s.alphabet & ? != 0 AND s.edition > ?";

  private SQL() {}
}
