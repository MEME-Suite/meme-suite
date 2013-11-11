var TextMotifEn = {"SPACE":1, "LINE":2, "MATRIX":4, "IUPAC":8,
  "WARN":16, "ERROR":32, "EAST": 64, "SOUTH" : 128};
if (Object.freeze) Object.freeze(TextMotifEn);

var TextMotifToken = function(index, text, type) {
  this.index = index;
  this.text = text;
  this.type = type;
  this.indicator = "";
};

var TextMotif = function(text, is_dna, motif_num) {
  "use strict";
  var i, j, k, token_re, match, last, has_nl, is_num;
  // initilize object vars
  this.text = text;
  this.is_dna = is_dna;
  this.tokens = [];
  this.pspm = null;
  // match a token, anything skipped is considered an illegal token
  token_re = /(?:(\s+)|([+]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)|([a-zA-Z\[\]]))/g;
  last = 0;
  while ((match = token_re.exec(text)) !== null) {
    if (match.index > last) { // illegal token!
      this.tokens.push(new TextMotifToken(last, text.substring(last, match.index),
            TextMotifEn.ERROR));
    }
    if (match[1] != null && match[1].length > 0) { // space
      has_nl = (match[0].indexOf('\n') != -1);
      this.tokens.push(new TextMotifToken(match.index, match[0],
          TextMotifEn.SPACE | (has_nl ? TextMotifEn.LINE : 0)));
    } else if (match[2] != null && match[2].length > 0) { // matrix
      this.tokens.push(new TextMotifToken(match.index, match[0], TextMotifEn.MATRIX));
    } else if (match[3] != null && match[3].length > 0) { // iupac
      this.tokens.push(new TextMotifToken(match.index, match[0], TextMotifEn.IUPAC));
    }
    last = token_re.lastIndex;
  }
  if (last < text.length) {
    this.tokens.push(new TextMotifToken(last, text.substring(last), TextMotifEn.ERROR));
  }
  // guess the type of the motif by the first interesting token
  for (i = 0; i < this.tokens.length; i++) {
    if (this.tokens[i].type == TextMotifEn.MATRIX) { // looks like MATRIX
      this.pspm = TextMotif.parse_matrix(this.is_dna, this.tokens, i, motif_num);
      break;
    } else if (this.tokens[i].type == TextMotifEn.IUPAC) { // looks like IUPAC
      this.pspm = TextMotif.parse_iupac(this.is_dna, this.tokens, i, motif_num);
      break;
    }
  }

};

// generates all the parts we need to do a pearson correlation
// with the codes
TextMotif.code_freqs = function(map, alen) {
  var code, cols, freqs, freq, i, indexes;
  cols = [];
  for (code in map) {
    if (!map.hasOwnProperty(code)) continue;
    freqs = [];
    for (i = 0; i < alen; i++) {
      freqs[i] = 0;
    }
    indexes = map[code];
    freq = 1.0 / indexes.length;
    for (i = 0; i < indexes.length; i++) {
      freqs[indexes[i]] += freq;
    }
    cols.push({"code": code, "freqs": freqs});
  }
  return cols;
};

TextMotif.dna_map = {
  "A": [0], "C": [1], "G": [2], "T": [3], "U": [3],
  "W": [0,3], "S": [1,2], "M": [0,1], "K": [2,3], "R": [0,2], "Y": [1,3],
  "B": [1,2,3], "D": [0,2,3], "H": [0,1,3], "V": [0,1,2],
  "N": [0,1,2,3]
};

TextMotif.dna_search = TextMotif.code_freqs(TextMotif.dna_map, 4);

TextMotif.codon_map = {
  "A": [0], "C": [1], "D": [2], "E": [3], "F": [4], "G": [5], "H": [6],
  "I": [7], "K": [8], "L": [9], "M": [10], "N": [11], "P": [12], "Q": [13],
  "R": [14], "S": [15], "T": [16], "V": [17], "W": [18], "Y": [19],
  "B": [2,11], "Z": [3,13], "J": [7,9],
  "X": [0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19]
};

TextMotif.codon_search = TextMotif.code_freqs(TextMotif.codon_map, 20);

TextMotif.find_code = function(column, search_space) {
  "use strict";
  var s, i, column2, diff, sum, best, code;
  code = search_space[0].code;
  best = Number.MAX_VALUE;
  for (s = 0; s < search_space.length; s++) {
    column2 = search_space[s].freqs;
    sum = 0;
    for (i = 0; i < column.length; i++) {
      diff = column[i] - column2[i];
      sum += diff*diff;
    }
    if (sum < best) {
      code = search_space[s].code;
      best = sum;
    }
  }
  return code;
};

TextMotif.find_codes = function(matrix, search_space) {
  var i, codes;
  codes = "";
  for (i = 0; i < matrix.length; i++) {
    codes += TextMotif.find_code(matrix[i], search_space);
  }
  return codes;
};


TextMotif.parse_iupac = function(is_dna, tokens, start, motif_num) {
  "use strict";
  var i, j, k, token, map, search, any, alen, lines, line, group_start, group_value, value;
  var expected, last, name, site_counts;
  if (is_dna) {
    map = TextMotif.dna_map; any = map["N"]; alen = 4; search = TextMotif.dna_search;
  } else {
    map = TextMotif.codon_map; any = map["X"]; alen = 20; search = TextMotif.codon_search;
  }

  // convert into a matrix of positions
  lines = [];
  line = [];
  group_start = -1;
  expected = -1;
  last = -1;
  for (i = start; i < tokens.length; i++) {
    token = tokens[i];
    if ((token.type & TextMotifEn.LINE) != 0) {
      if (group_start != -1) {
        if (group_value.length > 0) line.push(group_value);
        // a group was started but not finished
        tokens[group_start].type |= TextMotifEn.ERROR;
        // reset
        group_start = -1;
      }
      if (lines.length == 0) {
        expected = line.length;
      } else if (line.length < expected) {
        tokens[last].indicator = "\u2605"; // filled 5 point star
        tokens[last].type |= TextMotifEn.EAST;
      }
      lines.push(line);
      line = [];
      continue;
    } else if ((token.type & TextMotifEn.MATRIX) != 0) {
      token.type |= TextMotifEn.ERROR;
    }
    if ((token.type & TextMotifEn.IUPAC) == 0) continue;
    // an IUPAC token or a bracket past this point
    last = i;
    // mark anything past the expected size as an error
    if (expected != -1 && line.length >= expected) {
      token.type |= TextMotifEn.ERROR;
    }
    if (token.text == '[') {
      if (group_start == -1) {
        group_start = i;
        group_value = [];
      } else {
        token.type |= TextMotifEn.ERROR;
      }
    } else if (token.text == ']') {
      if (group_start != -1) {
        group_start = -1;
        if (group_value.length > 0) line.push(group_value);
      } else {
        token.type |= TextMotifEn.ERROR;
      }
    } else {
      value = map[token.text.toUpperCase()];
      if (typeof value === "undefined") {
        token.type |= TextMotifEn.ERROR;
        value = any; // treat as any
      }
      if (group_start == -1) {
        line.push(value);
      } else {
        // merge with group value
        j = 0; k = 0;
        while (j < group_value.length && k < value.length) {
          if (group_value[j] < value[k]) {
            j++;
          } else if (group_value[j] > value[k]) {
            group_value.splice(j, 0, value[k]);
            j++; k++;
          } else {
            j++; k++;
          }
        }
        for (;k < value.length; k++) {
          group_value.push(value[k]);
        }
      }
    }
  }
  if (group_start != -1) {
    if (group_value.length > 0) line.push(group_value);
    // a group was started but not finished
    tokens[group_start].type |= TextMotifEn.ERROR;
  }
  if (lines.length > 0 && line.length < expected && last != -1) {
    tokens[last].indicator = "\u2605"; // filled 5 point star
    tokens[last].type |= TextMotifEn.EAST;
  }
  lines.push(line);
  // convert into a probability matrix
  var size = lines[0].length;
  var pwm = [];
  for (i = 0; i < size; i++) {
    pwm[i] = [];
    // initialise pwm with pseudocount
    for (j = 0; j < alen; j++) {
      pwm[i][j] = 0;
    }
    // sum up counts from each line
    var counts = 0;
    for (j = 0; j < lines.length; j++) {
      line = lines[j];
      if (line.length <= i) continue;
      value = line[i];
      var count = 1.0 / value.length;
      for (k = 0; k < value.length; k++) {
        pwm[i][value[k]] += count;
      }
      counts++;
    }
    // normalise
    for (j = 0; j < alen; j++) {
      pwm[i][j] /= counts;
    }
  }
  site_counts = lines.length;
  if (site_counts == 1) site_counts = 20;
  name = motif_num + " " + TextMotif.find_codes(pwm, search);
  return new Pspm(pwm, name, 0, 0, site_counts, 0);
};

TextMotif.row_alen = function(lines, entry_pos) {
  return lines[entry_pos].length;
};

TextMotif.col_alen = function(lines, entry_pos) {
  var i;
  for (i = lines.length -1; i >= 0; i--) {
    if (lines[i].length > entry_pos) break;
  }
  return i+1;
};

TextMotif.row_accessor = function(lines, entry_pos, alpha_pos) {
  if (entry_pos >= lines.length) return null;
  if (alpha_pos >= lines[entry_pos].length) return null;
  return lines[entry_pos][alpha_pos];
};

TextMotif.col_accessor = function(lines, entry_pos, alpha_pos) {
  if (alpha_pos >= lines.length) return null;
  if (entry_pos >= lines[alpha_pos].length) return null;
  return lines[alpha_pos][entry_pos];
};

TextMotif.count_format = function(difference) {
   return (difference > 0 ? "+" : "") + difference.toFixed(1);
};

TextMotif.parse_matrix = function(is_dna, tokens, start, motif_num) {
  "use strict";
  var i, j, token, lines, line, alen, row_matrix, get_alen, get_entry;
  var size, entry_alen, full, pwm, counts, expected_counts, diff_counts, delta;
  var search, name, site_counts;
  // sort matrix tokens into lines
  lines = [];
  line = [];
  alen = (is_dna ? 4 : 20);
  search = (is_dna ? TextMotif.dna_search : TextMotif.codon_search);
  for (i = start; i < tokens.length; i++) {
    token = tokens[i];
    if ((token.type & TextMotifEn.LINE) != 0) {
      lines.push(line);
      line = [];
    } else if ((token.type & TextMotifEn.IUPAC) != 0) {
      token.type |= TextMotifEn.ERROR; // mark IUPAC tokens as illegal
    }
    if ((token.type & TextMotifEn.MATRIX) == 0) continue;
    // matrix tokens only past here
    line.push(token);
  }
  lines.push(line);

  // determine the orientation
  if (lines[0].length == alen) {
    // row matricies are preferred
    row_matrix = true;
  } else if (lines.length == alen) {
    row_matrix = false;
  } else {
    // uhoh, it doesn't seem to match the alphabet...
    // pick the closest orientation that is still smaller, 
    // if they're equal then assume it's a column matrix
    // because they're more likely to be typing more rows
    // then more columns.
    if (lines[0].length < alen && lines.length < alen) {
      if (lines[0].length > lines.length) {
        row_matrix = true;
      } else {
        row_matrix = false;
      }
    } else if (lines[0].length < alen) {
      row_matrix = true;
    } else if (lines.length < alen) {
      row_matrix = false;
    } else {
      // well there goes the theory that they're still typing it...
      // maybe they have the wrong alphabet selected?
      row_matrix = true;
    }
  }

  // generate pwm
  get_alen = (row_matrix ? TextMotif.row_alen : TextMotif.col_alen);
  get_entry = (row_matrix ? TextMotif.row_accessor : TextMotif.col_accessor);
  size = (row_matrix ? lines.length : lines[0].length);
  pwm = [];
  expected_counts = -1;
  delta = 0.1;
  for (i = 0; i < size; i++) {
    pwm[i] = [];
    counts = 0;
    // copy counts
    full = true;
    for (j = 0; j < alen; j++) {
      token = get_entry(lines, i, j);
      if (token != null) {
        pwm[i][j] = +(token.text);
      } else {
        pwm[i][j] = 0;
        full = false;
      }
      counts += pwm[i][j];
    }
    entry_alen = get_alen(lines, i);
    if (full && entry_alen == alen) {
      // check that the counts are the same
      if (expected_counts == -1) {
        expected_counts = counts;
      } else if (Math.abs(expected_counts - counts) > delta) {
        for (j = 0; j < alen; j++) {
          get_entry(lines, i, j).type |= TextMotifEn.WARN;
        }
        token = get_entry(lines, i, alen-1);
        token.indicator = TextMotif.count_format(expected_counts - counts);
        token.type |= (row_matrix ? TextMotifEn.EAST : TextMotifEn.SOUTH);
      }
    } else if (entry_alen > alen) {
      // check for extra numbers
      for (j = alen; j < entry_alen; j++) {
        token = get_entry(lines, i, j);
        if (token != null) token.type |= TextMotifEn.ERROR;
      }
    } else {
      token = get_entry(lines, i, entry_alen-1);
      token.indicator = "\u2605"; // filled 5 point star
      token.type |= (row_matrix ? TextMotifEn.EAST : TextMotifEn.SOUTH);
    }
    // check for zero counts
    if (counts == 0) {
      // evenly distribute a pseudocount
      // to ensure the pspm is not zero
      for (j = 0; j < alen; j++) {
        pwm[i][j] = 1.0 / alen;
      }
    } else {
      // normalise
      for (j = 0; j < alen; j++) {
        pwm[i][j] /= counts;
      }
    }
  }
  if (!row_matrix) {
    for (i = 1; i < lines.length; i++) {
      for (j = size; j < lines[i].length; j++) {
        lines[i][j].type |= TextMotifEn.ERROR;
      }
    }
  }
  name = motif_num + " " + TextMotif.find_codes(pwm, search);
  site_counts = Math.max(1, Math.round(expected_counts));
  // assume 20 sites for a probability matrix
  if (site_counts == 1) site_counts = 20;
  return new Pspm(pwm, name, 0, 0, site_counts, 0);
};

TextMotif.prototype.get_pspm = function() {
  "use strict";
  return this.pspm;
};

TextMotif.prototype.backdrop = function() {
  "use strict";
  var all, box, i, east, south, indicator;
  all = document.createElement("span");
  for (i = 0; i < this.tokens.length; i++) {
    if ((this.tokens[i].type & TextMotifEn.SPACE) !== 0) {
      all.appendChild(document.createTextNode(this.tokens[i].text));
    } else {
      box = document.createElement("span");
      box.className = "token";
      box.appendChild(document.createTextNode(this.tokens[i].text));
      if ((this.tokens[i].type & TextMotifEn.ERROR) !== 0) {
        box.className += "  error";
      } else if ((this.tokens[i].type & TextMotifEn.WARN) !== 0) {
        box.className += " warn";
      }
      east = ((this.tokens[i].type & TextMotifEn.EAST) !== 0);
      south = ((this.tokens[i].type & TextMotifEn.SOUTH) !== 0);
      if (east || south) {
        indicator = document.createElement("div");
        indicator.className = "indicator";
        indicator.className += (east ? " east" : " south");
        indicator.appendChild(document.createTextNode(this.tokens[i].indicator));
        box.appendChild(indicator);
      }
      all.appendChild(box);
    }
  }
  return all;
};

var MotifInput = function(container, popup, 
    text_hin, text_div, text_area, text_backdrop,
    file_surround, file_indicator, file_input, file_popup) {
  "use strict";
  // the div that surrounds the motif input
  this.container = container;
  // the canvas used for displaying a motif logo popup
  this.popup = popup;
  // text editor components
  this.text_hin = text_hin; // hidden input field where the motifs are written
  this.text_div = text_div; // the div that constrains the editor
  this.text_area = text_area; // the text input
  this.text_backdrop = text_backdrop; // the span where the text is replicated with additional formatting
  // file input components
  this.file_surround = file_surround;
  this.file_indicator = file_indicator;
  this.file_input = file_input;
  this.file_popup = file_popup;
  // other settings
  this.is_dna = true;
  this.alphabet = new Alphabet("ACGT");
  this.motif_limits = [];
  this.motifs = [];
  this.displayed_motif = null;
  this.last_x = 0;
  this.last_y = 0;
  this.file_parser = null;
};

MotifInput.prototype.file_update = function () {
  var file, me, handler, options;
  // cancel previous parsing operation
  if (this.file_parser) {
    this.file_parser.cancel();
    this.file_parser = null;
  }
  // check for a file to load
  if (!(file = this.file_input.files[0])) {
    // no file to load! Clear the status. 
    substitute_classes(this.file_surround, ["good", "warning", "error"], []);
    this.file_indicator.style.width = "0%";
    this.file_popup.innerHTML = "";
    return;
  }
  me = this;
  handler = {
    "begin": function(size) { me.file_begin(size); },
    "end": function (error_list) { me.file_end(error_list); },
    "progress": function (fraction) { me.file_progress(fraction); },
    "meta": function (info) { me.file_motif_meta(info); },
    "motif": function (motif) { me.file_motif(motif); }
  };
  this.file_parser = new MotifParser(handler);
  this.file_parser.process_blob(file);
};

MotifInput.prototype.file_begin = function (size) {
  substitute_classes(this.file_surround, ["warning", "error"], ["good"]);
  this.file_indicator.style.width = "0%";
};

MotifInput.prototype.file_end = function (error_list) {
  "use strict";
  var i, ul, li;
  this.file_indicator.style.width = "100%";
  if (error_list && error_list.length > 0) {
    substitute_classes(this.file_surround, ["good", "warning"], ["error"]);
    this.file_popup.innerHTML = "";
    ul = document.createElement("ul");
    for (i = 0; i < error_list.length; i++) {
      li = document.createElement("li");
      li.appendChild(document.createTextNode(error_list[i]));
      ul.appendChild(li);
    }
    this.file_popup.appendChild(ul);
  } else {
    substitute_classes(this.file_surround, ["good", "warning", "error"], []);
  }
};

MotifInput.prototype.file_progress = function (fraction) {
  this.file_indicator.style.width = (fraction * 100) + "%";
};

MotifInput.prototype.file_motif_meta = function (info) {

};

MotifInput.prototype.file_motif = function (motif) {

};

MotifInput.prototype.set_alphabet = function(alphabet) {
  "use strict";
  this.is_dna = (alphabet == "dna");
  if (this.is_dna) {
    this.alphabet = new Alphabet("ACGT");
  } else {
    this.alphabet = new Alphabet("ACDEFGHIKLMNPQRSTVWY");
  }
};

MotifInput.prototype.update = function() {
  "use strict";
  var nodes, text, line_starts, part, i, last, groups, box, bracket;
  // get the text
  text = this.text_area.value;
  // 1) find positions of line starts
  line_starts = [0];
  for (i = text.indexOf('\n'); i != -1; i = text.indexOf('\n', i + 1)) {
    line_starts.push(i + 1);
  }
  line_starts.push(text.length);
  // 2) find starts and ends of contiguous non-empty lines as each of these
  // will be processed as a motif.
  for (i = 0, last = -1, groups = []; i < (line_starts.length - 1); i++) {
    part = text.substring(line_starts[i], line_starts[i+1]);
    if (/^\s*$/.test(part)) {
      // empty line
      if (last != -1) {
        groups.push({"start": line_starts[last], "end": line_starts[i] - 1});
        last = -1;
      }
    } else {
      //non-empty line
      if (last == -1) {
        last = i;
      }
    }
  }
  if (last != -1) {
    groups.push({"start": line_starts[last], "end": text.length});
  }
  // 3) determine the type of each motif (IUPAC or matrix)
  this.motifs = [];
  nodes = document.createElement("span");
  for (i = 0; i < groups.length; i++) {
    if (i == 0) {
      if (groups[0].start > 0) {
        nodes.appendChild(document.createTextNode(text.substring(0, groups[0].start)));
      }
    } else  {
      nodes.appendChild(document.createTextNode(text.substring(groups[i-1].end, groups[i].start)));
    }
    var tmotif = new TextMotif(text.substring(groups[i].start, groups[i].end), this.is_dna, i+1);
    box = document.createElement("div");
    box.className = "motif_box";
    box.appendChild(tmotif.backdrop());
    bracket = document.createElement("div");
    bracket.className = "motif_bracket_left";
    box.appendChild(bracket);
    bracket = document.createElement("div");
    bracket.className = "motif_bracket_right";
    box.appendChild(bracket);
    nodes.appendChild(box);
    this.motifs[i] = tmotif;
  }
  if (groups.length == 0) {
    nodes.appendChild(document.createTextNode(text));
  } else if (groups[groups.length - 1].end < text.length) {
    nodes.appendChild(document.createTextNode(text.substring(groups[groups.length - 1].end)));
  }
  if (this.text_backdrop.firstChild) {
    this.text_backdrop.replaceChild(nodes, this.text_backdrop.firstChild);
  } else {
    this.text_backdrop.appendChild(nodes);
  }
  this.text_hin.value = this.as_meme();
  this.index_active_regions();
  this.update_popup();
};

MotifInput.prototype.set_source = function(source) {
  "use strict";
  var classes, i, seen;
  classes = this.container.className.replace(/^\s+/, '').replace(/\s+$/, '').split(/\s+/);
  seen = !(/^(text|file|embed)$/.test(source));
  for (i = 0; i < classes.length; i++) {
    if (!seen && classes[i] == source) {
      seen = true;
    } else  if (classes[i] == "text" || classes[i] == "file" || classes[i] == "embed") {
      classes.splice(i, 1);
      i--;
    }
  }
  if (!seen) classes.push(source);
  this.container.className = classes.join(" ");
};

MotifInput.prototype.index_active_regions = function() {
  var error_boxes, motif_boxes, i, node;
  var y, prev_end_y, limits;
  motif_boxes = this.text_backdrop.querySelectorAll(".motif_box");

  this.motif_limits = [];
  for (i = 0; i < motif_boxes.length; i++) {
    node = motif_boxes[i];
    y = 0;
    while (node != null && node != this.text_div) {
      y += node.offsetTop;
      node = node.offsetParent;
    }
    if (i > 0) {
      this.motif_limits[i-1] = ((y - prev_end_y) / 2) + prev_end_y;
    }
    prev_end_y = y + motif_boxes[i].offsetHeight;
  }
}

MotifInput.prototype.update_popup = function(x, y) {
  "use strict";
  var rel_box, rel_y, motif, is_error, i;
  // allow using previous arguments
  if (arguments.length >= 2) {
    this.last_x = x;
    this.last_y = y;
  } else {
    x = this.last_x;
    y = this.last_y;
  }
  // calculate relative to the editor box
  rel_box = this.text_div.getBoundingClientRect();
  rel_y = y - rel_box.top;
  // check to see if we have any choice
  if (this.motifs.length == 0) {
    motif = null;
    is_error = true;
  } else {
    // binary search for closest motif
    var imin, imax, imid;
    imin = 0;
    imax = this.motifs.length - 1;
    while (imin < imax) {
      imid = imin + Math.floor((imax - imin) / 2);
      // note imid < imax
      if (this.motif_limits[imid] < rel_y) {
        imin = imid + 1;
      } else {
        imax = imid;
      }
    }
    motif = this.motifs[imin];
  }
  // draw closest motif
  if (motif != null) {
    if (motif != this.displayed_motif) {
      draw_logo_on_canvas(logo_1(this.alphabet, "", motif.get_pspm()), this.popup, false, 0.5);
      this.displayed_motif = motif;
    }
  }
  toggle_class(this.popup, "logo_exists", motif != null);
};

MotifInput.prototype.as_meme = function() {
  var i, out, motif, pspm;
  out = "";
  for (i = 0; i < this.motifs.length; i++) {
    motif = this.motifs[i];
    pspm = motif.get_pspm();
    out += pspm.as_meme({"with_header": (i === 0)});
  }
  return out;
};

MotifInput.activate = function(container) {
  "use strict";
  var source, alphabet, text_surround, text_hin, text_div, text_area, text_backdrop;
  var popup, controler;
  var file_surround, file_indicator, file_input, file_popup;
  // make sure this hasn't been activated yet
  if (/\bactive\b/.test(container.className)) return;
  // lookup relevent components
  source = container.querySelector(".motif_source");
  alphabet = container.querySelector(".motif_alphabet");
  text_surround = container.querySelector(".editor");
  text_hin = text_surround.querySelector("input");
  text_div = text_surround.querySelector("div");
  text_area = text_surround.querySelector("textarea");
  text_backdrop = text_surround.querySelector("span");
  // get the file related parts
  file_surround = container.querySelector("span.motif_file");
  file_indicator = file_surround.querySelector("span.indicator");
  file_input = file_surround.querySelector("input");
  file_popup = file_surround.querySelector("div.popup");
  // create the popup
  popup = document.createElement("canvas");
  popup.className = "pop_logo";
  document.getElementsByTagName("body")[0].appendChild(popup);
  // activate motif editor
  controler = new MotifInput(container, popup, 
      text_hin, text_div, text_area, text_backdrop,
      file_surround, file_indicator, file_input, file_popup);
  controler.set_source(source.value);
  controler.set_alphabet(alphabet.value);
  text_backdrop.innerHTML = "";
  controler.update();
  // add event listeners
  // detect typing or pasting into motif text area
  text_area.addEventListener('input', function() {
    controler.update(); 
  }, false);
  // detect changes in the alphabet selection
  alphabet.addEventListener("change", function() {
    controler.set_alphabet(alphabet.value);
    controler.update();
  }, false);
  // detect changes in the motif source selection
  source.addEventListener("change", function() {
    controler.set_source(source.value);
  }, false);
  text_div.addEventListener("mousemove", function(e) {
    popup.style.left = (e.pageX + 5) + "px";
    popup.style.top = (e.pageY) + "px";
    controler.update_popup(e.clientX, e.clientY);
  }, false);
  text_div.addEventListener("mouseover", function(e) {
    toggle_class(popup, "mouseover", true);
  }, false);
  text_div.addEventListener("mouseout", function (e) {
    toggle_class(popup, "mouseover", false);
  }, false);
  text_surround.className += " active";
  file_input.addEventListener("change", function(e) {
    controler.file_update();
  }, false);
  container.className += " active";
};

MotifInput.activate_all = function() {
  var targets = document.querySelectorAll('.motif_input');
  var i = targets.length;
  while (i--) {
    MotifInput.activate(targets[i]);
  }
};

