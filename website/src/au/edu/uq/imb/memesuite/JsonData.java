package au.edu.uq.imb.memesuite;

import java.util.ArrayDeque;
import java.util.Deque;

public class JsonData {
  private String name;
  private JsonState state;
  private Deque<JsonState> stateStack;
  private JsonHandler handler;
  // states
  private final IdleState IDLE = new IdleState();
  private final ErrorState ERROR = new ErrorState();
  private final StartobjState STARTOBJ = new StartobjState();
  private final PropertyOrEndobjState PROPERTY_OR_ENDOBJ = new PropertyOrEndobjState();
  private final ColonState COLON = new ColonState();
  private final PropertyValueState PROPERTY_VALUE = new PropertyValueState();
  private final CommaOrEndobjState COMMA_OR_ENDOBJ = new CommaOrEndobjState();
  private final PropertyState PROPERTY = new PropertyState();
  private final ValueOrEndlstState VALUE_OR_ENDLST = new ValueOrEndlstState();
  private final CommaOrEndlstState COMMA_OR_ENDLST = new CommaOrEndlstState();
  private final ListValueState LIST_VALUE = new ListValueState();


  public JsonData() {
    this.name = "";
    this.state = this.IDLE;
    this.stateStack = new ArrayDeque<JsonState>();
    this.handler = new JsonHandlerAdapter();
  }

  public void setHandler(JsonHandler handler) {
    this.handler = (handler == null ? new JsonHandlerAdapter() : handler);
  }

  public void begin(String name) {
    this.name = name;
    this.state = this.STARTOBJ;
  }

  public boolean process(JsonToken token) {
    this.state.process(token);
    return (this.state != this.ERROR);
  }

  /*
   * Default JSON handler which does nothing.
   */
  public static class JsonHandlerAdapter implements JsonHandler {
    public void jsonStartData(String name){}
    public void jsonEndData(){}
    public void jsonStartObject(){}
    public void jsonEndObject(){}
    public void jsonStartList(){}
    public void jsonEndList(){}
    public void jsonStartProperty(String name){}
    public void jsonEndProperty(){}
    public void jsonValue(Object value){}
    public void jsonError(){}
  }

  /*
   * JSON parsing state
   */
  private interface JsonState {
    protected abstract void process(JsonToken token);
  }

  private class IdleState implements JsonState {
    protected void process(JsonToken token) {
      //do nothing
    }
  }

  private class ErrorState extends IdleState {}

  private class StartobjState implements JsonState {
    protected void process(JsonToken token) {
      if (token.getType() == JsonToken.STARTOBJ) {
        JsonData.this.state = PROPERTY_OR_ENDOBJ;
        JsonData.this.handler.jsonStartData(this.name);
        JsonData.this.handler.jsonStartObject();
      } else {
        // parsing failure!
        JsonData.this.state = JsonData.this.ERROR;
        JsonData.this.handler.jsonError();
      }
    }
  }

  private class PropertyOrEndobjState implements JsonState {
    protected void process(JsonToken token) {
      if (token.getType() == JsonType.STRING) {
        JsonData.this.handler.jsonStartProperty(token.getString());
        JsonData.this.state = JsonData.this.COLON;
      } else if (token.getType() == JsonType.ENDOBJ) {
        JsonData.this.handler.jsonEndObject();
        JsonData.this.state = JsonData.this.stateStack.removeFirst();
        if (JsonData.this.state == JsonData.this.COMMA_OR_ENDOBJ) {
          JsonData.this.handler.jsonEndProperty();
        } else if (JsonData.this.state == JsonData.this.IDLE_STATE) {
          JsonData.this.handler.jsonEndData();
        }
      } else {
        // parsing failure!
        JsonData.this.state = JsonData.this.ERROR;
        JsonData.this.handler.jsonError();
      }
    }
  }

  private class ColonState implements JsonState {
    protected void process(JsonToken token) {
      if (token.getType() == JsonType.COLON) {
        JsonData.this.state = JsonData.this.COLON;
      } else {
        // parsing failure!
        JsonData.this.state = JsonData.this.ERROR;
        JsonData.this.handler.jsonError();
      }
    }
  }

  private class PropertyValueState implements JsonState {
    protected void process(JsonToken token) {
      switch (token.getType()) {
        case STRING:
        case NUMBER:
        case TRUE:
        case FALSE:
        case NULL:
          JsonData.this.state = JsonData.this.COMMA_OR_ENDOBJ;
          JsonData.this.handler.jsonValue(token.getValue());
          JsonData.this.handler.jsonEndProperty();
          break;
        case STARTOBJ:
          JsonData.this.stateStack.addFirst(JsonData.this.COMMA_OR_ENDOBJ);
          JsonData.this.state = JsonData.this.PROPERTY_OR_ENDOBJ;
          JsonData.this.handler.jsonStartObject();
          break;
        case STARTLST:
          JsonData.this.stateStack.addFirst(JsonData.this.COMMA_OR_ENDOBJ);
          JsonData.this.state = JsonData.this.VALUE_OR_ENDLST;
          JsonData.this.handler.jsonStartList();
          break;
        default:
          // parsing failure!
          JsonData.this.state = JsonData.this.ERROR;
          JsonData.this.handler.jsonError();
      }
    }
  }

  private class CommaOrEndobjState implements JsonState {
    protected void process(JsonToken token) {
      if (token.getType() == JsonType.COMMA) {
        JsonData.this.state = JsonData.this.PROPERTY;
      } else if (token.getType() == JsonType.ENDOBJ) {
        JsonData.this.state = JsonData.this.stateStack.removeFirst();
        JsonData.this.handler.jsonEndObject();
        if (JsonData.this.state == JsonData.this.COMMA_OR_ENDOBJ) {
          JsonData.this.handler.jsonEndProperty();
        } else if (JsonData.this.state == JsonData.this.IDLE_STATE) {
          JsonData.this.handler.jsonEndData();
        }
      } else {
        // parsing failure!
        JsonData.this.state = JsonData.this.ERROR;
        JsonData.this.handler.jsonError();
      }
    }
  }

  private class PropertyState implements JsonState {
    protected void process(JsonToken token) {
      if (token.getType() == JsonType.STRING) {
        JsonData.this.state = JsonData.this.COLON;
        JsonData.this.handler.jsonStartProperty(token.getString());
      } else {
        // parsing failure!
        JsonData.this.state = JsonData.this.ERROR;
        JsonData.this.handler.jsonError();
      }
    }
  }

  private class ValueOrEndlstState implements JsonState {
    protected void process(JsonToken token) {
      switch (token.getType()) {
        case STRING:
        case NUMBER:
        case TRUE:
        case FALSE:
        case NULL:
          JsonData.this.state = JsonData.this.COMMA_OR_ENDLST;
          JsonData.this.handler.jsonValue(token.getValue());
          break;
        case STARTOBJ:
          JsonData.this.stateStack.addFirst(JsonData.this.COMMA_OR_ENDLST);
          JsonData.this.state = JsonData.this.PROPERTY_OR_ENDOBJ;
          JsonData.this.handler.jsonStartObject();
          break;
        case STARTLST:
          JsonData.this.stateStack.addFirst(JsonData.this.COMMA_OR_ENDLST);
          JsonData.this.state = JsonData.this.VALUE_OR_ENDLST;
          JsonData.this.handler.jsonStartList();
          break;
        case ENDLST:
          JsonData.this.state = JsonData.this.stateStack.removeFirst();
          JsonData.this.handler.jsonEndList();
          if (JsonData.this.state == JsonData.this.COMMA_OR_ENDOBJ) {
            JsonData.this.handler.jsonEndProperty();
          }
          break;
        default:
          // parsing failure!
          JsonData.this.state = JsonData.this.ERROR;
          JsonData.this.handler.jsonError();
      }
    }
  }

  private class CommaOrEndlstState implements JsonState {
    protected void process(JsonToken token) {
      if (token.getType() == JsonType.COMMA) {
        JsonData.this.state = JsonData.this.LIST_VALUE;
      } else if (token.getType() == JsonType.ENDLST) {
        JsonData.this.state = JsonData.this.stateStack.removeFirst();
        JsonData.this.handler.jsonEndList();
        if (JsonData.this.state == JsonData.this.COMMA_OR_ENDOBJ) {
          JsonData.this.handler.jsonEndProperty();
        }
      } else {
        // parsing failure!
        JsonData.this.state = JsonData.this.ERROR;
        JsonData.this.handler.jsonError();
      }
    }
  }

  private class ListValueState implements JsonState {
    protected void process(JsonToken token) {
      switch (token.getType()) {
        case STRING:
        case NUMBER:
        case TRUE:
        case FALSE:
        case NULL:
          JsonData.this.state = JsonData.this.COMMA_OR_ENDLST;
          JsonData.this.handler.jsonValue(token.getValue());
          break;
        case STARTOBJ:
          JsonData.this.stateStack.addFirst(JsonData.this.COMMA_OR_ENDLST);
          JsonData.this.state = JsonData.this.PROPERTY_OR_ENDOBJ;
          Jsondata.this.handler.jsonStartObject();
          break;
        case STARTLST:
          JsonData.this.stateStack.addFirst(JsonData.this.COMMA_OR_ENDLST);
          JsonData.this.state = JsonData.this.VALUE_OR_ENDLST;
          JsonData.this.handler.jsonStartList();
        default:
        // parsing failure!
        JsonData.this.state = JsonData.this.ERROR;
        JsonData.this.handler.jsonError();
      }
    }
  }
}
