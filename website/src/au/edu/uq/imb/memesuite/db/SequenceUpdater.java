package au.edu.uq.imb.memesuite.db;

import au.edu.uq.imb.memesuite.data.Alphabet;
import au.edu.uq.imb.memesuite.data.SequenceInfo;
import org.apache.commons.net.ftp.FTP;
import org.apache.commons.net.ftp.FTPClient;
import org.apache.commons.net.ftp.FTPReply;
import org.sqlite.SQLiteDataSource;
import org.xeustechnologies.jtar.TarEntry;
import org.xeustechnologies.jtar.TarInputStream;

import java.io.*;
import java.sql.Connection;
import java.sql.PreparedStatement;
import java.sql.ResultSet;
import java.sql.SQLException;
import java.util.logging.Level;
import java.util.logging.Logger;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.zip.GZIPInputStream;
import java.util.zip.ZipEntry;
import java.util.zip.ZipInputStream;

import static au.edu.uq.imb.memesuite.db.SQL.*;

/**
 * This is the base class of the sequence updaters. It implements shared functionality.
 */
public abstract class SequenceUpdater implements Runnable {
  protected SQLiteDataSource dataSource;
  protected File binDir;
  protected File dbDir;
  private static Logger logger = Logger.getLogger("au.edu.uq.imb.memesuite.updatedb.updater");
  private static Pattern statsPattern = Pattern.compile("^(\\d+) (\\d+) (\\d+) (\\d+\\.\\d+) (\\d+)$");

  public SequenceUpdater(SQLiteDataSource dataSource, File binDir, File dbDir) {
    this.dataSource = dataSource;
    this.binDir = binDir;
    this.dbDir = dbDir;
  }

  public interface Source extends SequenceInfo {
    int getRetrieverId();
    String getCategoryName();
    String getListingName();
    Alphabet getSequenceAlphabet();
    int getSequenceEdition();
    String getSequenceVersion();
    String generateLocalName();
    String generateDescription();
    void setPackedFile(File file);
    File getPackedFile();
    void setSequenceFile(File file);
    File getSequenceFile();
    void setBgFile(File file);
    File getBgFile();
    void setStats(long count, long minLen, long maxLen, double avgLen, double stdDLen, long totalLen);
  }

  public static abstract class FtpSource implements Source {
    abstract String getRemoteHost();
    abstract String getRemoteDir();
    abstract String getRemoteName();
    abstract long getRemoteSize();
    public String getRemotePath() {
      return getRemoteDir() + "/" + getRemoteName();
    }
    public String getRemoteUrl() {
      return "ftp://" + getRemoteHost() + getRemotePath();
    }
    public String getRemoteExt() {
      String name = getRemoteName();
      int firstDot = name.indexOf('.');
      if (firstDot != -1) {
        return name.substring(firstDot);
      }
      return "";
    }
  }


  protected boolean sourceExists(Source genome) throws SQLException {
    boolean exists = false;
    Connection connection = null;
    try {
      connection = dataSource.getConnection();
      PreparedStatement statement = connection.prepareStatement(SELECT_SEQUENCE_FILE_BY_INFO);
      statement.setString(1, genome.getCategoryName());
      statement.setString(2, genome.getListingName());
      statement.setInt(3, genome.getSequenceAlphabet().toInt());
      statement.setInt(4, genome.getSequenceEdition());
      ResultSet resultSet = statement.executeQuery();
      if (resultSet.next()) {
        exists = true;
      }
      resultSet.close();
      statement.close();
      connection.close();
      connection = null;
    } finally {
      if (connection != null) {
        try {
          connection.close();
        } catch (SQLException e) {
          logger.log(Level.SEVERE, "Unable to close database connection after error.");
        }
      }
    }
    return exists;
  }

  protected boolean loginFtp(FTPClient ftp, String host) throws IOException {
    int reply;
    ftp.setAutodetectUTF8(true);
    logger.log(Level.INFO, "Attempting connection to " + host + ".");
    ftp.connect(host);
    reply = ftp.getReplyCode();
    if (!FTPReply.isPositiveCompletion(reply)) {
      logger.log(Level.SEVERE, "Connection attempt failed.");
      ftp.disconnect();
      return false;
    }
    logger.log(Level.INFO, "Logging in.");
    if (!ftp.login("anonymous", "meme@nbcr.net")) {
      logger.log(Level.SEVERE, "Log in attempt failed.");
      ftp.disconnect();
      return false;
    }
    logger.log(Level.INFO, "Setting file type to binary.");
    if (!ftp.setFileType(FTP.BINARY_FILE_TYPE)) {
      logger.log(Level.SEVERE, "Unable to set file type to binary.");
      ftp.disconnect();
      return false;
    }
    ftp.enterLocalPassiveMode();
    return true;
  }

  protected boolean downloadFtpSource(FTPClient ftp, FtpSource genome) throws IOException {
    // create the downloads directory if it does not exist
    File download_dir = new File(dbDir, "downloads");
    if (download_dir.exists()) {
      if (!download_dir.isDirectory()) {
        throw new IOException("Unable to create download directory \"" +
            download_dir + "\" as a file with that name already exists!");
      }
    } else if (!download_dir.mkdirs()) {
      throw new IOException("Unable to create download directory \"" +
          download_dir + "\" as the mkdirs command failed!");
    }
    File target = new File(download_dir, genome.generateLocalName() +
        genome.getRemoteExt());

    FileOutputStream out = null;
    InputStream in = null;
    try {
      long downloaded_size = (target.exists() ? target.length() : 0);
      logger.log(Level.INFO, "Downloading " + genome.getRemoteUrl());
      out = new FileOutputStream(target, true);
      ftp.setRestartOffset(downloaded_size);
      in = ftp.retrieveFileStream(genome.getRemotePath());
      long lastUpdateTime = System.currentTimeMillis();
      int read;
      byte[] buffer = new byte[2048];
      while ((read = in.read(buffer)) != -1) {
        out.write(buffer, 0, read);
        downloaded_size += read;
        long now = System.currentTimeMillis();
        if (now - lastUpdateTime > 500) {
          System.out.print("\r\033[KDownloading " + genome.getRemoteUrl() + " " +
              downloaded_size + "/" + genome.getRemoteSize());
          lastUpdateTime = now;
        }
      }
      out.close();
      out = null;
      in.close();
      in = null;
    } finally {
      if (in != null) {
        try {
          in.close();
        } catch (IOException e) {
          logger.log(Level.WARNING, "Ignoring failure to close FTP InputStream.", e);
        }
      }
      if (out != null) {
        try {
          out.close();
        } catch (IOException e) {
          logger.log(Level.WARNING, "Ignoring failure to close downloaded file OutputStream.", e);
        }
      }
    }
    if (!ftp.completePendingCommand()) {
      logger.log(Level.WARNING, "File transfer command failed.");
      return false;
    }
    logger.log(Level.INFO, "Download complete");
    genome.setPackedFile(target);
    return true;
  }

  private static boolean isZip(File file) {
    return file.getName().endsWith(".zip");
  }

  private static boolean isGzipTar(File file) {
    return file.getName().endsWith(".tar.gz");
  }

  private static String ext(Alphabet alphabet) {
    switch (alphabet) {
      case RNA:
        return ".fra";
      case DNA:
        return ".fna";
      case PROTEIN:
        return ".faa";
    }
    return ".fa";
  }

  protected boolean unpackSequences(Source genome) throws IOException {
    byte[] buffer = new byte[2048];
    int read;
    logger.log(Level.INFO, "Unpacking sequence data in \"" + genome.getPackedFile() + "\".");
    File sequenceFile = new File(dbDir, genome.generateLocalName() + ext(genome.getSequenceAlphabet()));
    OutputStream sequenceOut = new BufferedOutputStream(new FileOutputStream(sequenceFile));
    if (isZip(genome.getPackedFile())) {
      logger.log(Level.INFO, "Treating \"" + genome.getPackedFile() + "\" as ZIP.");
      ZipInputStream zis = new ZipInputStream(new FileInputStream(genome.getPackedFile()));
      ZipEntry entry;
      while ((entry = zis.getNextEntry()) != null) {
        String fileName = entry.getName();
        if (!entry.isDirectory() && fileName.endsWith(".fa")) {
          while ((read = zis.read(buffer)) != -1) {
            sequenceOut.write(buffer, 0, read);
          }
          sequenceOut.write('\n'); // just in case the sequence doesn't end with a newline
        }
      }
      zis.closeEntry();
      zis.close();

    } else if (isGzipTar(genome.getPackedFile())) {
      logger.log(Level.INFO, "Treating \"" + genome.getPackedFile() + "\" as GZIPed TAR.");
      TarInputStream tis = new TarInputStream(new BufferedInputStream(new GZIPInputStream(new FileInputStream(genome.getPackedFile()))));
      TarEntry entry;
      while ((entry = tis.getNextEntry()) != null) {
        String fileName = entry.getName();
        if (!entry.isDirectory() && fileName.endsWith(".fa")) {
          while ((read = tis.read(buffer)) != -1) {
            sequenceOut.write(buffer, 0, read);
          }
          sequenceOut.write('\n');
        }
      }
      sequenceOut.flush();
      tis.close();
    } else { // assume a GZIPed FASTA file
      logger.log(Level.INFO, "Treating \"" + genome.getPackedFile() + "\" as GZIPed FASTA.");
      GZIPInputStream gis = new GZIPInputStream(new FileInputStream(genome.getPackedFile()));
      while ((read = gis.read(buffer)) != -1) {
        sequenceOut.write(buffer, 0, read);
      }
      gis.close();
    }
    sequenceOut.close();
    genome.setSequenceFile(sequenceFile);
    if (!genome.getPackedFile().delete()) {
      logger.log(Level.WARNING, "Unable to delete packed sequences \"" + genome.getPackedFile() + "\"");
    }
    genome.setPackedFile(null);
    return true;
  }

  protected boolean processSequences(Source genome) throws IOException {
    logger.log(Level.INFO, "Calculating sequence background and statistics");
    String prog = new File(binDir, "fasta-get-markov").getPath();
    String seqs = genome.getSequenceFile().getName();
    String bg = seqs + ".bfile";
    File bgFile = new File(dbDir, bg);
    ProcessBuilder builder;
    builder = new ProcessBuilder(prog, "-nostatus", "-m", "1", seqs, bg);
    builder.directory(dbDir);
    builder.redirectErrorStream(true);
    Process process = builder.start();
    process.getOutputStream().close();// we don't want to send anything to the process
    BufferedReader in = new BufferedReader(new InputStreamReader(process.getInputStream()));
    long seqCount = 0l, seqMinLen = 0l, seqMaxLen = 0l, seqTotalLen = 0l;
    double seqAvgLen = 0.0, seqStdDLen = 0.0;
    boolean foundSummary = false;
    String line;
    while ((line = in.readLine()) != null) {
      Matcher m = statsPattern.matcher(line);
      if (m.matches()) {
        try {
          seqCount = Long.parseLong(m.group(1), 10);
          seqMinLen = Long.parseLong(m.group(2), 10);
          seqMaxLen = Long.parseLong(m.group(3), 10);
          seqAvgLen = Double.parseDouble(m.group(4));
          seqStdDLen = 0.0;//TODO need to modifiy fasta-get-markov to calculate standard deviation
          seqTotalLen = Long.parseLong(m.group(5), 10);
        } catch (NumberFormatException e) {
          throw new IOException("Unable to parse " + prog + " summary", e);
        }
        foundSummary = true;
      }
    }
    in.close();
    // wait for process to exit
    while (true) {
      try {
        process.waitFor();
        break;
      } catch (InterruptedException e) {
        // ignore, spurious interrupted exceptions can occur
      }
    }
    if (process.exitValue() != 0) {
      throw new IOException("Command (" +
          builder.toString() + ") failed with exit status " + process.exitValue() );
    }
    if (!foundSummary) {
      throw new IOException("Expected " + prog + " to print summary statistics but none was found!");
    }
    genome.setBgFile(bgFile);
    genome.setStats(seqCount, seqMinLen, seqMaxLen, seqAvgLen, seqStdDLen, seqTotalLen);
    return true;
  }

  protected void recordSequences(Source genome) throws SQLException {
    logger.log(Level.INFO, "Creating database record");
    Connection connection = null;
    try {
      PreparedStatement ps;
      ResultSet rs;
      Long categoryId = null, listingId = null;
      connection = dataSource.getConnection();
      // get or create the category
      ps = connection.prepareStatement(SELECT_CATEGORY_BY_NAME);
      ps.setString(1, genome.getCategoryName());
      rs = ps.executeQuery();
      if (rs.next()) {
        categoryId = rs.getLong(1);
      }
      rs.close();
      ps.close();
      if (categoryId == null) {
        ps = connection.prepareStatement(INSERT_CATEGORY);
        ps.setString(1, genome.getCategoryName());
        ps.executeUpdate();
        rs = ps.getGeneratedKeys();
        if (!rs.next()) throw new SQLException("Failed to get generated keys");
        categoryId = rs.getLong(1);
        rs.close();
        ps.close();
      }
      // get or create the listing
      ps = connection.prepareStatement(SELECT_LISTING_BY_NAME);
      ps.setLong(1, categoryId);
      ps.setString(2, genome.getListingName());
      rs = ps.executeQuery();
      if (rs.next()) {
        listingId = rs.getLong(1);
      }
      rs.close();
      ps.close();
      if (listingId == null) {
        ps = connection.prepareStatement(INSERT_LISTING);
        ps.setLong(1, categoryId);
        ps.setString(2, genome.getListingName());
        ps.setString(3, genome.generateDescription());
        ps.executeUpdate();
        rs = ps.getGeneratedKeys();
        if (!rs.next()) throw new SQLException("Failed to get generated keys");
        listingId = rs.getLong(1);
        rs.close();
        ps.close();
      }
      // create the sequence file entry
      ps = connection.prepareStatement(INSERT_SEQUENCE_FILE);
      ps.setInt(1, genome.getRetrieverId());
      ps.setLong(2, listingId);
      ps.setInt(3, genome.getSequenceAlphabet().toInt());
      ps.setInt(4, genome.getSequenceEdition());
      ps.setString(5, genome.getSequenceVersion());
      ps.setString(6, genome.getSequenceFile().getName());
      ps.setString(7, genome.getBgFile().getName());
      ps.setLong(8, genome.getSequenceCount());
      ps.setLong(9, genome.getTotalLength());
      ps.setLong(10, genome.getMinLength());
      ps.setLong(11, genome.getMaxLength());
      ps.setDouble(12, genome.getAverageLength());
      ps.setDouble(13, genome.getStandardDeviationLength());
      ps.executeUpdate();
      ps.close();
      connection.close();
      connection = null;
    } catch (SQLException e) {
      logger.throwing("UCSCGenomeUpdater", "create_db_record", e);
      throw e;
    } finally {
      if (connection != null) {
        try {
          connection.close();
        } catch (SQLException e) {
          logger.log(Level.SEVERE, "Unable to close database connection.");
        }
      }
    }
  }
}
