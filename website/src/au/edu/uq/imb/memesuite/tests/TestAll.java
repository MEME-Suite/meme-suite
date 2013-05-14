package au.edu.uq.imb.memesuite.tests;

import org.junit.runner.JUnitCore;
import org.junit.runner.RunWith;
import org.junit.runner.Result;
import org.junit.runner.notification.Failure;
import org.junit.runners.Suite;
import org.junit.runners.Suite.SuiteClasses;

@RunWith(Suite.class)
@SuiteClasses({ TestAlphabet.class, TestMotifDBList.class })
public class TestAll {
  public static void main(String[] args) {
    System.out.println("Running tests");
    Result result = JUnitCore.runClasses(TestAll.class);
    System.out.println("[" + result.getRunCount() + " run | " + 
        result.getIgnoreCount() + " ignored | " + result.getFailureCount() +
        " failed]");
    for (Failure failure : result.getFailures()) {
      System.out.println(failure.toString());
    }
    if (result.wasSuccessful()) {
      System.out.println("SUCCESS");
    } else {
      System.out.println("FAILURE");
      System.exit(1);
    }
  }
}
