package au.edu.uq.imb.memesuite.tests;

import static org.junit.Assert.*;

import org.junit.*;
import org.junit.runner.RunWith;
import org.junit.runners.JUnit4;

import java.io.File;
import java.io.IOException;
import java.sql.SQLException;
import java.util.concurrent.TimeUnit;

import au.edu.uq.imb.memesuite.Category;
import au.edu.uq.imb.memesuite.DatabaseList.CategoryView;
import au.edu.uq.imb.memesuite.DatabaseList.ListingView;
import au.edu.uq.imb.memesuite.Listing;
import au.edu.uq.imb.memesuite.MotifDBList;
import au.edu.uq.imb.memesuite.MotifListing;
import au.edu.uq.imb.memesuite.MotifListingFile;

@RunWith(JUnit4.class)
public class TestMotifDBList {

  @BeforeClass
  public static void testSetup() {

  }

  @AfterClass
  public static void testCleanup() {

  }

  @Ignore
  @Test
  public void runTest() throws ClassNotFoundException, IOException, SQLException {
    //TODO write a real test, 
    //this only runs on my computer and it doesn't actually check anything
    String path = "/home/james/baileysvn/databases/motif_databases";
    // first load the motifs
    MotifDBList list = MotifDBList.load(
        new File[]{new File(path + "/motif_db.csv")}, //path to csv file
        new File(path), // path to motifs mentioned in csv file
        30, // refresh time
        TimeUnit.SECONDS // refresh unit
        );
    // now get the categories
    CategoryView categoryView = list.getCategories();
    while (categoryView.hasNext()) {
      Category category = categoryView.next();
      System.out.println("Category: " + category.getName());
      ListingView listingView = list.getListings(category.getID());
      while (listingView.hasNext()) {
        Listing listing = listingView.next();
        System.out.println("Listing: " + listing.getName());
        MotifListing motifListing = list.getMotifListing(listing.getID());
        for (MotifListingFile motifFile : motifListing.getMotifFiles()) {
          System.out.println("File: [" + motifFile.getID() + "]\t" + motifFile.getFileName());
        }
      }
      listingView.close();
    }
    categoryView.close();
  }
}
