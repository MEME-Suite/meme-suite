package au.edu.uq.imb.memesuite.util;

import java.util.*;

/**
 * Display status updates from multiple threads by cycling between which is
 * currently displayed on a timer.
 */
public final class MultiSourceStatus extends TimerTask {
  private boolean override;
  private long updateRate;
  private long changeRate;
  private long fastChangeRate;
  private PriorityQueue<StatusSource> statusQueue;
  private StatusSource displayed;
  private boolean updated;
  private long lastChanged;
  private Timer timer;

  /**
   * Constructs a multi source status.
   * @param updateRate the rate (in milliseconds) at which the status messages are updated.
   * @param changeRate the rate (in milliseconds) at which the sources are cycled.
   * @param fastChangeRate the rate (in milliseconds) at which a done source is cycled.
   */
  public MultiSourceStatus(long updateRate, long changeRate,
      long fastChangeRate) {
    this.updateRate = updateRate;
    this.changeRate = changeRate;
    this.fastChangeRate = fastChangeRate;
    statusQueue = new PriorityQueue<StatusSource>();
    displayed = null;
    updated = false;
    lastChanged = System.currentTimeMillis();
    timer = null;
  }

  /**
   * Add a status message source to the multi source status.
   * @param source the source to add.
   * @return an object to manage the source.
   */
  public synchronized StatusSource addStatusSource(Object source) {
    StatusSource statusSource = new StatusSource(source);
    if (displayed == null) {
      displayed = statusSource;
      updated = true;
      if (!override) {
        timer = new Timer(true);
        timer.scheduleAtFixedRate(this, 0, updateRate);
      }
    } else {
      statusQueue.add(statusSource);
    }
    return statusSource;
  }

  private void show(String display) {
    System.out.print("\r\033[K\r" + display);
  }

  /**
   * Called by a Timer to update the status message.
   */
  public synchronized void run() {
    if (override) return;
    if (displayed == null) return;
    long rate = (displayed.done ? fastChangeRate : changeRate);
    long now = System.currentTimeMillis();
    if (now - lastChanged > rate) {
      lastChanged = now;
      if (statusQueue.isEmpty()) {
        if (displayed.done) {
          displayed = null;
          timer.cancel();
          timer = null;
          return;
        }
      } else {
        StatusSource temp = statusQueue.poll();
        if (!displayed.done) statusQueue.add(displayed);
        displayed = temp;
        updated = true;
      }
    }
    if (updated) {
      show(displayed.getStatus());
      updated = false;
    }
  }

  public synchronized void override(String display) {
    override = true;
    if (timer != null)  {
      timer.cancel();
      timer = null;
    }
    show(display);
  }

  public synchronized void cancelOverride() {
    // can only cancel override if it was actually active
    if (override) {
      override = false;
      // only start the timer when there is something to display
      if (displayed != null) {
        timer = new Timer(true);
        timer.scheduleAtFixedRate(this, 0, updateRate);
      }
    }
  }

  /**
   * Keeps track of a status message source.
   */
  public final class StatusSource implements Comparable<StatusSource> {
    private long lastSeen;
    private Object source;
    private boolean done;

    private StatusSource(Object source) {
      lastSeen = System.currentTimeMillis();
      this.source = source;
    }

    /**
     * Called to indicated that the status message should be updated from
     * the source object.
     */
    public void update() {
      synchronized (MultiSourceStatus.this) {
        if (displayed == this) {
          updated = true;
        }
      }
    }

    /**
     * The status message will be displayed one final time before
     * begin removed from the cycle.
     */
    public void done() {
      synchronized (MultiSourceStatus.this) {
        done = true;
      }
    }

    /**
     * Returns the status message and updates the last seen time.
     * @return the status message.
     */
    private String getStatus() {
      lastSeen = System.currentTimeMillis();
      return source.toString();
    }

    @Override
    public int compareTo(StatusSource statusSource) {
      if (this.lastSeen < statusSource.lastSeen) {
        return -1;
      } else if (this.lastSeen > statusSource.lastSeen) {
        return 1;
      } else {
        return 0;
      }
    }
  }
}
