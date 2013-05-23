package au.edu.uq.imb.memesuite.tests;

import org.junit.runner.JUnitCore;
import org.junit.runner.RunWith;
import org.junit.runner.Result;
import org.junit.runner.notification.Failure;
import org.junit.runners.Suite;
import org.junit.runners.Suite.SuiteClasses;

@RunWith(Suite.class)
@SuiteClasses({
  TestAlphabet.class,
  TestBMString.class,
  TestFastaParser.class,
  TestMotifDBList.class
})
public class TestAll {
  public static void main(String[] args) {
    System.out.println("Running tests");
    Result result = JUnitCore.runClasses(TestAll.class);
    for (Failure failure : result.getFailures()) {
      System.out.println(failure.toString());
    }
    int succ = result.getRunCount() - result.getFailureCount();
    System.out.println("Done [" + succ + " succeeded | " +
        result.getFailureCount() + " failed | " +
        result.getIgnoreCount() + " skipped]");
    if (result.wasSuccessful()) {
      System.out.println("SUCCESS");
    } else {
      System.out.println("FAILURE");
      System.exit(1);
    }
  }
}
