function rad2deg(rad) {
  return rad * 180 / Math.PI;
}

function str2rgba(colour) {
  var rgb_re = /^\s*rgb\s*\(\s*(\d{1,3})(%?)\s*,\s*(\d{1,3})(%?)\s*,\s*(\d{1,3})(%?)\s*\)\s*$/;
  var rgba_re = /^\s*rgba\s*\(\s*(\d{1,3})(%?)\s*,\s*(\d{1,3})(%?)\s*,\s*(\d{1,3})(%?)\s*,\s*(\d{1,3})(%?)\s*\)\s*$/;
  colour = colour.replace(/^\s\s*/, '').replace(/\s\s*$/, ''); //trim
  colour = colour.toLowerCase();
  if (colour == "maroon") {// #800000
    return {'red': 128, 'green': 0, 'blue': 0, 'alpha': 255};
  } else if (colour == "red") { // #FF0000
    return {'red': 255, 'green': 0, 'blue': 0, 'alpha': 255};
  } else if (colour == "orange") { // FFA500
    return {'red': 255, 'green': 165, 'blue': 0, 'alpha': 255};
  } else if (colour == "yellow") { // #FFFF00
    return {'red': 255, 'green': 255, 'blue': 0, 'alpha': 255};
  } else if (colour == "olive") { // #808000
    return {'red': 128, 'green': 128, 'blue': 0, 'alpha': 255};
  } else if (colour == "purple") { // #800080
    return {'red': 128, 'green': 0, 'blue': 128, 'alpha': 255};
  } else if (colour == "fuchsia") { // #FF00FF
    return {'red': 255, 'green': 0, 'blue': 255, 'alpha': 255};
  } else if (colour == "white") { // #FFFFFF
    return {'red': 255, 'green': 255, 'blue': 255, 'alpha': 255};
  } else if (colour == "lime") { // #00FF00
    return {'red': 0, 'green': 255, 'blue': 0, 'alpha': 255};
  } else if (colour == "green") { // #008000
    return {'red': 0, 'green': 128, 'blue': 0, 'alpha': 255};
  } else if (colour == "navy") { // #000080
    return {'red': 0, 'green': 0, 'blue': 128, 'alpha': 255};
  } else if (colour == "blue") { // #0000FF
    return {'red': 0, 'green': 0, 'blue': 255, 'alpha': 255};
  } else if (colour == "aqua") { // #00FFFF
    return {'red': 0, 'green': 255, 'blue': 255, 'alpha': 255};
  } else if (colour == "teal") { // #008080
    return {'red': 0, 'green': 128, 'blue': 128, 'alpha': 255};
  } else if (colour == "black") { // #000000
    return {'red': 0, 'green': 0, 'blue': 0, 'alpha': 255};
  } else if (colour == "silver") { // #C0C0C0
    return {'red': 192, 'green': 192, 'blue': 192, 'alpha': 255};
  } else if (colour == "gray") { // #808080
    return {'red': 128, 'green': 128, 'blue': 128, 'alpha': 255};
  }
  var matches;
  matches = rgb_re.exec(colour);
  if (matches) {
    var red = parseInt(matches[1]);
    if (matches[2] == "%") red = Math.round((red * 255) / 100);
    var green = parseInt(matches[3]);
    if (matches[4] == "%") green = Math.round((green * 255) / 100);
    var blue = parseInt(matches[5]);
    if (matches[6] == "%") blue = Math.round((blue * 255) / 100);
    return {'red': red, 'green': green, 'blue': blue, 'alpha': 255};
  }
  matches = rgba_re.exec(colour);
  if (matches) {
    var red = parseInt(matches[1]);
    if (matches[2] == "%") red = Math.round((red * 255) / 100);
    var green = parseInt(matches[3]);
    if (matches[4] == "%") green = Math.round((green * 255) / 100);
    var blue = parseInt(matches[5]);
    if (matches[6] == "%") blue = Math.round((blue * 255) / 100);
    var alpha = parseInt(matches[7]);
    if (matches[8] == "%") alpha = Math.round((alpha * 255) / 100);
    return {'red': red, 'green': green, 'blue': blue, 'alpha': alpha};
  }
  // can't understand colour choice
  throw new Error("Failed to parse colour");
}

function rgba2str(colour) {
  return "rgba(" + colour['red'] + ", " + colour['green'] + ", " + 
    colour['blue'] + ", " + colour['alpha'] + ")";
}

// splits a font string into words
function split_words(str) {
  var words = [];
  var start = -1;
  var space = /\s/;
  var single_quote = false;
  var double_quote = false;
  // read words
  for (var i = 0; i < str.length; i++) {
    if (start == -1) {
      if (!space.test(str.charAt(i))) {
        switch (str.charAt(i)) {
          case "'":
            single_quote = true;
            start = i + 1;
            break;
          case '"':
            double_quote = true;
            start = i + 1;
            break;
          default:
            start = i;
        }
      }
    } else {
      if (!single_quote && !double_quote) {
        if (space.test(str.charAt(i))) {
          var len = i - start;
          if (len > 0) words.push(str.substr(start, len));
          start = -1;
        } else if (str.charAt(i) == "'" || str.charAt(i) == '"') {
          throw new Error("Quote in the middle of an unquoted word!");
        }
      } else if (single_quote) {
        if (str.charAt(i) == "'") {
          var len = i - start;
          if (len > 0) words.push(str.substr(start, len));
          start = -1;
          single_quote = false;
        }
      } else if (double_quote) {
        if (str.charAt(i) == '"') {
          var len = i - start;
          if (len > 0) words.push(str.substr(start, len));
          start = -1;
          double_quote = false;
        }
      }
    }
  }
  if (start != -1) {
    if (single_quote || double_quote) throw new Error("Unterminated quoted region");
    words.push(str.substr(start));
  }
  return words;
}


function str2font(font) {
  var styles = ["normal", "italic", "oblique", "inherit"];
  var variants = ["normal", "small-caps"];
  var weights = ["normal", "bold", "100", "200", "300", "400", 
      "500", "600", "700", "800", "900", "bolder", "lighter"];
  var sizes = ["xx-small", "x-small", "small", "medium", "large", 
      "x-large", "xx-large", "larger", "smaller"];
  var units = ["px", "em", "ex", "ch", "rem", "vh", "vw", "vm", 
      "mm", "cm", "in", "pt", "pc", "%"];

  // defaults
  var f_style = "normal";
  var f_variant = "normal";
  var f_weight = "normal";
  // split into words
  var offset = 0;
  var parts = split_words(font);
  // check for the font style
  var word = parts[offset].toLowerCase();
  for (var i = 0; i < styles.length; i++) {
    if (word == styles[i]) {
      f_style = word;
      offset++;
      break;
    }
  }
  // check for the font variant
  word = parts[offset].toLowerCase();
  for (var i = 0; i < variants.length; i++) {
    if (word == variants[i]) {
      f_variant = word;
      offset++;
      break;
    }
  }
  // check for the font weight
  word = parts[offset].toLowerCase();
  for (var i = 0; i < weights.length; i++) {
    if (word == weights[i]) {
      f_weight = word;
      offset++;
      break;
    }
  }
  // convert numeric strings into numbers
  if (/^[1-9]00$/.test(f_weight)) f_weight = parseInt(f_weight);
  // replace synonyms for numeric weights
  if (f_weight == "normal") f_weight = 400;
  else if (f_weight == "bold") f_weight = 700;
  // now look ahead for the '/' that indicates the optional line height and split it into 3 words
  var slash_re = /^([^\/]*)\/([^\/]*)/;
  for (var i = offset; i < parts.length; i++) {
    var slash_split = slash_re.exec(parts[i]);
    if (slash_split) {
      var split_up = [];
      if (slash_split[1] != "") split_up.push(slash_split[1]);
      split_up.push("/");
      if (slash_split[2] != "") split_up.push(slash_split[2]);
      parts.splice(i, 1, split_up);
      break;
    }
  }
  // find the font size
  var f_size;
  var f_unit;
  // now look for the word based font sizes
  word = parts[offset].toLowerCase();
  for (var i = 0; i < sizes.length; i++) {
    if (word == sizes[i]) {
      f_size = word;
      offset++;
      break;
    }
  }
  if (f_size) {
    // In the initial implementation I'm not supporting relative font sizes
    throw new Error("Unsupported font size '" + f_size + "'");
  }
  // if a word based font size was not found then look for a number based one
  if (f_size === undefined) {
    // split up the number into the number and unit components
    var size_num_re = /^([+-]?\d+(?:\.\d+)?)([^\d]*)$/;
    var size_num_split = size_num_re.exec(parts[offset]);
    if (!size_num_split) {
      // error
      throw new Error("Can not find the font size in the font.");
    }
    var split_up = [size_num_split[1]];
    if (size_num_split[2] != "") split_up.push(size_num_split[2]);
    parts.splice(offset, 1, split_up);
    // get the number
    f_size = parseFloat(parts[offset++]);
    // get the unit
    word = parts[offset].toLowerCase();
    for (var i = 0; i < units.length; i++) {
      if (word == units[i]) {
        f_unit = word;
        offset++;
        break;
      }
    }
    if (!f_unit) {
      //check if the size is zero, because then we can assume pixels
      if (f_size == 0) { 
        f_unit = "px";
      } else {
        // error
        throw new Error("Can not find a unit for a non-zero font size.");
      }
    } else if (f_unit == "mm") { 
      f_size = f_size * 480 / 127; // at 96 DPI there are about 3.8 pixels to the mm
      f_unit = "px";
    } else if (f_unit == "cm") {
      f_size = f_size * 4800 / 127; // at 96 DPI there are about 38 pixels to the cm
      f_unit = "px";
    } else if (f_unit == "in") {
      f_size = f_size * 96; // at 96 DPI there are 96 pixels in an inch
      f_unit = "px";
    } else if (f_unit == "pt") {
      f_size = f_size * 4 / 3; // at 96 DPI, there are 72 pts in 1 inch
      f_unit = "px";
    } else if (f_unit = "pc") {
      f_size *= 16; // at 96 DPI, there are 12 points to a pica
      f_unit = "px";
    } else if (f_unit == "vh") { 
      // get the viewport height in pixels, divide by 1000 and multiply by this number
      throw new Error("Unsupported unit type 'vh'");
    } else if (f_unit == "vw") {
      // get the viewport width in pixels, divide by 1000 and multiply by this number
      throw new Error("Unsupported unit type 'vw'");
    } else if (f_unit == "vm") {
      // get the viewport width and height, take the minimum, divide by 1000 and multiply by this number
      throw new Error("Unsupported unit type 'vm'");
    } else {
      // In my first attempt I'm not going support the other unit types which are
      // em - calculated font size of the element, depends on the inherited font-size of the element
      // ex - x height of the font, depends on the inherited font-size
      // ch - the width of a 0, depends on the inherited font-size
      // rem - root element em, depends on the font-size of the root element
      // vh - 1/100th of the height of the viewport
      // vw - 1/100th of the width of the viewport
      // vm - 1/100th of the minimum of the width or height of the viewport
      throw new Error("Unsupported unit type '" + f_unit + "'");
    } 
  }
  // check for the "/"
  var f_lineheight;
  var f_lineheight_unit;
  if (parts[offset] == "/") {
    offset++;
    // parse the line height
    // check for the 'normal' keyword
    if (parts[offset] == "normal") {
      f_lineheight = "normal";
    } else {
      // split the line height into the number and unit
      var lh_num_re = /^([+-]?\d+(?:\.\d+)?)([^\d]*)$/;
      var lh_num_split = lh_num_re.exec(parts[offset]);
      if (!lh_num_split) {
        // error
        throw new Error("Can not find the font size in the font.");
      }
      var split_up = [lh_num_split[1]];
      if (lh_num_split[2] != "") split_up.push(lh_num_split[2]);
      parts.splice(offset, 1, lh_num_split);
      // get the line height
      f_lineheight = parseFloat(parts[offset++]);
      // get the unit
      word = parts[offset].toLowerCase();
      for (var i = 0; i < units.length; i++) {
        if (word == units[i]) {
          f_lineheight_unit = word;
          offset++;
          break;
        }
      }
    }
  } else {
    f_lineheight = "normal";
  }
  f_family = [];
  for (var i = offset; i < parts.length; i++) f_family.push(parts[i]);

  return {"style" : f_style, "variant" : f_variant, "weight": f_weight, 
    "size": f_size, "font": f_family};
}

var EpsState = function(copy) {
  // canvas vars
  this.fillStyle = {'red': 0, 'green': 0, 'blue': 0, 'alpha': 255};
  this.strokeStyle = {'red': 0, 'green': 0, 'blue': 0, 'alpha': 255};
  this.lineWidth = 1.0;
  this.lineCap = "butt";
  this.lineJoin = "miter";
  this.miterLimit = 10.0;
  this.font = {
    'style': 'normal', 
    'variant': 'normal', 
    'weight': 400, // equal to normal 
    'size': 16, // 12 pt at 96 DPI 
    'font': ['Times New Roman']
  };
  if (copy) {
    this.fillStyle = copy.fillStyle;
    this.strokeStyle = copy.strokeStyle;
    this.lineWidth = copy.lineWidth;
    this.lineCap = copy.lineCap;
    this.lineJoin = copy.lineJoin;
    this.miterLimit = copy.miterLimit;
    this.font = copy.font;
  }
};


var EpsContext = function(width, height) {
  var title = "Image Title";
  var creator = "Image Creator";
  var date = new Date();
  // private parameters
  this.width = width;
  this.height = height;
  this.stack = [];
  this.saved_states = [];
  this.current_state = new EpsState();
  this.eps_text = 
    "%!PS-Adobe-3.0 EPSF-3.0\n" + 
    "%%Title: " + title + "\n" + 
    "%%Creator: " + creator + "\n" +
    "%%CreationDate: " + date.toUTCString() + "\n" + 
    "%%BoundingBox: 0 0 " + width + " " + height + "\n" +
    "%%Pages: 0\n" +
    "%%DocumentFonts:\n" +
    "%%EndComments\n" +
    "0 " + height + " translate\n" + 
    "1 -1 scale\n";
  // create public interface
  this.unpack(this.current_state);
};

// set the properties from a given EpsState
EpsContext.prototype.unpack = function(state) {
  this.fillStyle = rgba2str(state.fillStyle);
  this.strokeStyle = rgba2str(state.strokeStyle);
  this.lineWidth = state.lineWidth;
  this.lineCap = state.lineCap;
  this.lineJoin = state.lineJoin;
  this.miterLimit = state.miterLimit;
  this.font = state.font;
  // unsupported properties, set defaults if they don't exist
  if (!this.hasOwnProperty('shadowOffsetX')) this.shadowOffsetX = 0;
  if (!this.hasOwnProperty('shadowOffsetY')) this.shadowOffsetY = 0;
  if (!this.hasOwnProperty('shadowBlur')) this.shadowBlur = 0;
  if (!this.hasOwnProperty('shadowColor')) this.shadowColor = "rgba(0, 0, 0, 0)";
  if (!this.hasOwnProperty('globalAlpha')) this.globalAlpha = 1.0;
  if (!this.hasOwnProperty('globalCompositeOperation')) this.globalCompositeOperation = "source-over";
};


// look for differences between the current state and the settings to see 
// what has changed. Apply the changes to the eps file.
EpsContext.prototype.detect = function() {
  var fill_style = str2rgba(this.fillStyle);

};


// saves the current state on the stack
EpsContext.prototype.save = function() {
  this.detect();
  // gsave
  this.eps_text += "gsave\n";
  this.stack.push(new EpsState(this.current_state));
};

// restores the last saved state
EpsContext.prototype.restore = function() {
  this.detect();
  // grestore
  this.eps_text += "grestore\n";
  this.current_state = this.stack.pop();
  this.unpack(this.current_state);
};

// start a path
EpsContext.prototype.beginPath = function() {
  this.detect();
  // newpath
  this.eps_text += "newpath\n";
};

// join the current position to the path start
EpsContext.prototype.closePath = function() {
  this.detect();
  // closepath
  this.eps_text += "closepath\n";
};

// move the current position
EpsContext.prototype.moveTo = function(x, y) {
  this.detect();
  // moveto
  this.eps_text += x + " " + y + " moveto\n"
};

// join the current position to a new position and update the current position
EpsContext.prototype.lineTo = function(x, y) {
  this.detect();
  // lineto
  this.eps_text += x + " " + y + " lineto\n"
};

// add a rectangle to the path
EpsContext.prototype.rect = function(x, y, width, height) {
  this.moveTo(x, y);
  this.lineTo(x + width, y);
  this.lineTo(x + width, y + height);
  this.lineTo(x, y + height);
  this.closePath();
};

// add an arc to the path
EpsContext.prototype.arc = function(x, y, radius, startAngle, endAngle, anticlockwise) {
  this.detect();
  if (anticlockwise) {
    // command "X Y RADIUS START_ANGLE END_ANGLE arc"
    this.eps_text += x + " " + y + " " + radius + " " + rad2deg(startAngle) + " " + rad2deg(endAngle) + " arcn\n";
  } else {
    // command "X Y RADIUS START_ANGLE END_ANGLE arcn"
    this.eps_text += x + " " + y + " " + radius + " " + rad2deg(startAngle) + " " + rad2deg(endAngle) + " arc\n";
  }
};

// imagine two lines, one going from the current position to point 1 and
// another going from point 1 to point 2. 
// Now imagine a circle of the given radius which touches the two lines at at 
// two tangental points T01 and T12. Add a line to the path that goes from
// the current position to T01 and add the arc which goes from T01 to T12.
// see http://www.dbp-consulting.com/tutorials/canvas/CanvasArcTo.html
EpsContext.prototype.arcTo = function(cpx1, cpy1, cpx2, cpy2, radius) {
  this.detect();
  // command "X1 Y1 X2 Y2 RADIUS arct"
  this.eps_text += cpx1 + " " + cpy1 + " " + cpx2 + " " + cpy2 + " " + radius + " arct\n";
};

EpsContext.prototype.quadraticArcTo = function(cpx, cpy, x, y) {
  /* 
   For the equations below the following variable name prefixes are used: 
     qp0 is the quadratic curve starting point (you must keep this from your 
        last point sent to moveTo(), lineTo(), or bezierCurveTo() ). 
     qp1 is the quadratic curve control point (this is the cpx,cpy you would 
        have sent to quadraticCurveTo() ). 
     qp2 is the quadratic curve ending point (this is the x,y arguments you 
        would have sent to quadraticCurveTo() ). 
   We will convert these points to compute the two needed cubic control points 
    (the starting/ending points are the same for both 
   the quadratic and cubic curves. 
 
   The exact equations for the two cubic control points are: 
     cp0 = qp0 and cp3 = qp2 
     cp1 = qp0 + (qp1 - qp0) * ratio 
     cp2 = cp1 + (qp2 - qp0) * (1 - ratio) 
     where ratio = (sqrt(2) - 1) * 4 / 3 exactly (approx. 0.5522847498307933984022516322796) 
                   if the quadratic is an approximation of an elliptic arc, 
                      and the cubic must approximate the same arc, or 
           ratio = 2.0 / 3.0 for keeping the same quadratic curve. 
 
   In the code below, we must compute both the x and y terms for each point separately. 
 
    cp1x = qp0x + (qp1x - qp0x) * ratio; 
    cp1y = qp0y + (qp1y - qp0y) * ratio; 
    cp2x = cp1x + (qp2x - qp0x) * (1 - ratio); 
    cp2y = cp1y + (qp2y - qp0y) * (1 - ratio); 
 
   We will now  
     a) replace the qp0x and qp0y variables with currentX and currentY 
        (which *you* must store for each moveTo/lineTo/bezierCurveTo) 
     b) replace the qp1x and qp1y variables with cpx and cpy (which we would 
        have passed to quadraticCurveTo) 
     c) replace the qp2x and qp2y variables with x and y. 
   which leaves us with:  
  */  
  var ratio = 2.0 / 3.0; // 0.5522847498307933984022516322796 if the Bezier is 
                        // approximating an elliptic arc with best fitting  
  var cp1x = this.currentX + (cpx - this.currentX) * ratio;  
  var cp1y = this.currentY + (cpy - this.currentY) * ratio;  
  var cp2x = cp1x + (x - this.currentX) * (1 - ratio);  
  var cp2y = cp1y + (y - this.currentY) * (1 - ratio);  
  
  // and now call cubic Bezier curve to function   
  this.bezierCurveTo( cp1x, cp1y, cp2x, cp2y, x, y );
};

// add a bezier curve to the path
EpsContext.prototype.bezierCurveTo = function(cp1x, cp1y, cp2x, cp2y, x, y) {
  this.detect();
  // command "CP1X CP1Y CP2X CP2Y X Y curveto"
  this.eps_text += cp1x + " " + cp1y + " " + cp2x + " " + cp2y + " " + x + " " + y + " curveto";
};

// stroke the current path
EpsContext.prototype.stroke = function() {
  this.detect();
  // stroke
  this.eps_text += "stroke\n";
};

// fill the current path
EpsContext.prototype.fill = function() {
  this.detect();
  // fill
  this.eps_text += "fill\n";
};

// create a clipping region from the current path
EpsContext.prototype.clip = function() {
  this.detect();
  // clip
  this.eps_text += "clip\n";
};

// Draws a filled rectangle
EpsContext.prototype.fillRect = function(x, y, width, height) {
  this.detect();
  // rectfill
  this.eps_text += x + " " + y + " " + width + " " + height + " rectfill\n";
};

// Draws a rectangular outline
EpsContext.prototype.strokeRect = function(x, y, width, height) {
  this.detect();
  // rectstroke
  this.eps_text += x + " " + y + " " + width + " " + height + " rectstroke\n";
};

// Clears the specified area and makes it transparent.
EpsContext.prototype.clearRect = function(x, y, width, height) {
  this.detect();
  // fill a rectangle with white in the cleared region
  // EPS doesn't do transparency so this is as close as it can get
  // command "1 setgray X Y WIDTH HEIGHT rectfill"
  throw new Error("Not implemented");
};

EpsContext.prototype.measureText = function(textToMeasure) {
  throw new Error("Not implemented");
};

// Draws a filled string
EpsContext.prototype.fillString = function(string, x, y) {
  this.detect();
  // lookup the font with "/FONT_NAME findfont" (leaves FONT on stack)
  // scale the font with "FONT SIZE scalefont" (leaves FONT on stack
  // set the font with "FONT setfont"
  // move the printing location with "X Y moveto"
  // various measurement commands will be needed to do center alignment etc
  // like "stringwidth"
  // show the text with "(STRING) show"
  throw new Error("Not implemented");
};

// move the canvas origin
EpsContext.prototype.translate = function(dx, dy) {
  this.detect();
  // command "DELTA_X DELTA_Y translate"
  this.eps_text += dx + " " + dy + " translate\n";
};

// rotate around the canvas origin
EpsContext.prototype.rotate = function(angle) {
  this.detect();
  // command "DEGREES rotate" (note need to convert angle from radians to degrees)
  this.eps_text += rad2deg(angle) + " rotate\n";
};

// scale 
EpsContext.prototype.scale = function(scale_x, scale_y) {
  this.detect();
  // command "SCALE_X SCALE_Y scale
  this.eps_text += scale_x + " " + scale_y + " scale\n";
};

// multiplies the current transform matrix by the matrix described by:
// m11    m21   dx
// m12    m22   dy
// 0      0     1
EpsContext.prototype.transform = function(m11, m12, m21, m22, dx, dy) {
  this.detect();
  // command "[M11 M12 M21 M22 DX DY] concat"
  this.eps_text += "[" + m11 + " " + m12 + " " + m21 + " " + m22 + " " + dx + " " + dy + "] concat\n";
};

// reset transform matrix to the identity matrix then call transform
EpsContext.prototype.setTransform = function(m11, m12, m21, m22, dx, dy) {
  // command:
  // "[1 0 0 1 0 0] defaultmatrix setmatrix 0 height translate 1 -1 scale "
  // "[M11 M12 M21 M22 DX DY] concat"
  this.eps_text += "[1 0 0 1 0 0] defaultmatrix setmatrix\n";
  this.eps_text += "0 " + this.height + " translate\n";
  this.eps_text += "1 -1 scale\n";
  this.transform(m11, m12, m21, m22, dx, dy);
};

// return the EPS text
EpsContext.prototype.eps = function() {
  return this.eps_text + "showpage\n";
};
