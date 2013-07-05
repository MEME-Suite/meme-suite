package au.edu.uq.imb.memesuite.db;

import au.edu.uq.imb.memesuite.data.Alphabet;
import org.apache.commons.net.ftp.*;
import org.jsoup.Jsoup;
import org.jsoup.nodes.Document;
import org.jsoup.nodes.Element;
import org.jsoup.select.Elements;
import org.sqlite.SQLiteDataSource;

import java.io.IOException;
import java.net.SocketException;
import java.sql.Connection;
import java.sql.PreparedStatement;
import java.sql.ResultSet;
import java.sql.SQLException;
import java.util.*;
import java.util.logging.Level;
import java.util.logging.Logger;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

import static au.edu.uq.imb.memesuite.db.SQL.*;

/**
 * TODO input description
 */
public class UCSCGenomeUpdater extends  SequenceUpdater {
  private static Logger logger = Logger.getLogger("au.edu.uq.imb.memesuite.updatedb.ucsc");
  private static Pattern spacePattern = Pattern.compile("^[\\p{Z}\\s]]*$");
  private static final String HOST = "hgdownload.cse.ucsc.edu";
  private static final String PATH = "/goldenPath";

  public UCSCGenomeUpdater(SQLiteDataSource dataSource) {
    super(dataSource);
  }

  private boolean isSpace(String value) {
    return spacePattern.matcher(value).matches();
  }

  private boolean sequenceExists(UCSCGenome genome) {
    boolean exists = false;
    Connection connection = null;
    try {
      connection = dataSource.getConnection();
      PreparedStatement statement = connection.prepareStatement(SELECT_SEQUENCE_FILE_BY_INFO);
      statement.setString(1, genome.getCategoryName());
      statement.setString(2, genome.getListingName());
      statement.setInt(3, Alphabet.DNA.toInt());
      statement.setInt(4, genome.getEdition());
      ResultSet resultSet = statement.executeQuery();
      if (resultSet.next()) {
        exists = true;
      }
      resultSet.close();
      statement.close();
      connection.close();
      connection = null;
    } catch (SQLException e) {
      logger.log(Level.SEVERE, "Failed to query if the sequence exists!", e);
    } finally {
      if (connection != null) {
        try {
          connection.close();
        } catch (SQLException e) {
          logger.log(Level.SEVERE, "Unable to close database connection.");
        }
      }

    }
    return exists;
  }


  @Override
  public void run() {
    // FTP URL: ftp://hgdownload.cse.ucsc.edu/goldenPath/
    // Human Genome:
    // ftp://hgdownload.cse.ucsc.edu/goldenPath/hg(16|17|18)/bigZips/chromaFa.zip
    // ftp://hgdownload.cse.ucsc.edu/goldenPath/hg19/bigZips/chromaFa.tar.gz
    List<UCSCGenome> genomes = new ArrayList<UCSCGenome>();
    // get a listing of species
    try {
      Document doc = Jsoup.connect("http://genome.ucsc.edu/FAQ/FAQreleases.html").get();
      Elements rows = doc.select("table.descTbl tr");
      String group = null;
      String species = null;
      for (int i = 0; i < rows.size(); i++) {
        Element row = rows.get(i);
        Elements rowItems = row.select("td");
        if (rowItems.size() != 5) continue;
        String speciesOrGroup, version, releaseDate, releaseName, status;
        speciesOrGroup = rowItems.get(0).text();
        version = rowItems.get(1).text();
        releaseDate = rowItems.get(2).text();
        releaseName = rowItems.get(3).text();
        status = rowItems.get(4).text();
        if (!isSpace(speciesOrGroup)) {
          if (isSpace(version) &&  isSpace(releaseDate) && isSpace(releaseName) && isSpace(status)) {
            group = speciesOrGroup;
            continue;
          } else {
            species = speciesOrGroup;
          }
        }
        if (!status.equals("Available") || group == null || species == null) continue;
        genomes.add(new UCSCGenome(group, species, version, releaseDate, releaseName));
      }
    } catch (IOException e) {
      logger.log(Level.SEVERE, "Unable to get species listing");
      return;
    }
    if (genomes.isEmpty()) {
      logger.log(Level.SEVERE, "Failed parsing the genome releases from the FAQ... No genomes found!");
      return;
    }
    // query the database to see which genomes we already have
    // and remove them so we don't download them again
    Iterator<UCSCGenome> iterator = genomes.iterator();
    while (iterator.hasNext()) {
      if (sequenceExists(iterator.next())) {
        iterator.remove();
      }
    }

    FTPClient ftp = new FTPClient();
    FTPClientConfig config = new FTPClientConfig();
    ftp.configure(config);
    boolean error = false;
    try {
      int reply;
      logger.log(Level.INFO, "Attempting connection to " + HOST + ".");
      ftp.connect(HOST);
      reply = ftp.getReplyCode();
      if (!FTPReply.isPositiveCompletion(reply)) {
        logger.log(Level.SEVERE, "Connection attempt failed.");
        ftp.disconnect();
        return;
      }
      logger.log(Level.INFO, "Logging in.");
      if (!ftp.login("anonymous", "meme@nbcr.net")) {
        logger.log(Level.SEVERE, "Log in attempt failed.");
        ftp.disconnect();
        return;
      }
      logger.log(Level.INFO, "Setting file type to binary.");
      if (!ftp.setFileType(FTP.BINARY_FILE_TYPE)) {
        logger.log(Level.SEVERE, "Unable to set file type to binary.");
        ftp.disconnect();
        return;
      }
      for (UCSCGenome genome : genomes) {
        String genomePath = "/goldenPath/" + genome.getVersion() + "/bigZips";
        logger.log(Level.INFO, "Looking for " + genome.getVersion() + " sequences at " + genomePath);
        FTPFile[] files = ftp.mlistDir(genomePath, new SequenceFileFilter(genome.getVersion()));
        if (files.length == 0) {
          logger.log(Level.WARNING, "Skipping " + genome.getVersion() + " as no sequence found.");
          continue;
        }
        FTPFile sequenceFile;
        if (files.length == 1) {
          sequenceFile = files[0];
        } else {
          int priority, bestPriority;
          Pattern priority1 = Pattern.compile(
            "^(" +
            "chromFa\\.(tar\\.gz|zip)|" +
            Pattern.quote(genome.getVersion()) + "\\.(?:fa\\.gz|tar\\.gz|zip)|" +
            ")$"
          );
          Pattern priority2 = Pattern.compile(
            "^(" +
            Pattern.quote(genome.getVersion()) + "\\.softmask\\.fa\\.gz|" +
            "soft[mM]ask2?\\.(fa\\.gz|zip)|"+
            "allFa\\.tar\\.gz|" +
            "GroupFa\\.zip" +
            ")$"
          );
          priority = 4;
          sequenceFile = files[0];
          for (FTPFile file : files) {
            if (priority > 1 && priority1.matcher(file.getName()).matches()) {
              priority = 1;
              sequenceFile = file;
            } else if (priority > 2 && priority2.matcher(file.getName()).matches()) {
              priority = 2;
              sequenceFile = file;
            } else if (priority > 3) {
              priority = 3;
              sequenceFile = file;
            }
          }
        }
        logger.log(Level.INFO, "Found sequences " + genomePath + "/" + sequenceFile.getName());
      }
      ftp.logout();
      ftp.disconnect();
    } catch (SocketException e) {
      logger.log(Level.SEVERE, "Error", e);
    } catch (IOException e) {
      logger.log(Level.SEVERE, "Error", e);
    }

  }

  private static class UCSCGenome {
    private String group;
    private String species;
    private String version;
    private String releaseDate;
    private String releaseName;
    private int edition;

    private static Pattern editionPattern = Pattern.compile("^[a-zA-Z]+(\\d+)$");

    public UCSCGenome(String group, String species, String version, String releaseDate, String releaseName) {
      Matcher m = editionPattern.matcher(version);
      if (!m.matches()) throw new IllegalArgumentException("UCSC version does not match expected pattern");
      this.group = group;
      this.species = species;
      this.version = version;
      this.releaseDate = releaseDate;
      this.releaseName = releaseName;
      this.edition = Integer.parseInt(m.group(1), 10);
    }

    public String getGroup() {
      return group;
    }

    public String getSpecies() {
      return species;
    }

    public String getVersion() {
      return version;
    }

    public String getReleaseDate() {
      return releaseDate;
    }

    public String getReleaseName() {
      return releaseName;
    }

    public int getEdition() {
      return edition;
    }

    public String getCategoryName() {
      return "UCSC " + group;
    }

    public String getListingName() {
      return species;
    }
  }

  private static class SequenceFileFilter implements FTPFileFilter {
    private Pattern namePattern;
    public SequenceFileFilter(String version) {
      namePattern = Pattern.compile(
          "^(" +
          "chromFa\\.(tar\\.gz|zip)|" +
          Pattern.quote(version) + "\\.(?:(?:softmask2?\\.)?fa\\.gz|tar\\.gz|zip)|" +
          "soft[mM]ask2?\\.(fa\\.gz|zip)|"+
          "allFa\\.tar\\.gz|" +
          "GroupFa\\.zip|" +
          "[sS]caffoldFa\\.(zip|gz)" +
          ")$"
      );
    }

    @Override
    public boolean accept(FTPFile ftpFile) {
      if (ftpFile == null) return false;
      if (ftpFile.isDirectory()) return false;
      return namePattern.matcher(ftpFile.getName()).matches();
    }
  }
}
