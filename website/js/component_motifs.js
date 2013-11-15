
var MotifInput = function(container, options) {
  "use strict";
  var me, i, alphabet, alphabet_enabled;
  // parameters
  this.container = container;
  this.options = options;
  // other settings
  this.is_dna = true;
  this.alphabet = new Alphabet("ACGT");
  this.text_motif_bounds = [];
  this.text_motifs = [];
  this.last_update = Date.now() - 500;
  this.update_timer = null;
  // keeps track of the currently drawn motif logo in the popup
  this.displayed_motif = null;
  // keeps track of where the mouse was last
  this.last_x = 0;
  this.last_y = 0;
  // file parsing related stuff
  this.file_parser = null;
  this.file_error_list = [];
  // get the source selector
  this.source = this.container.querySelector("select.motif_source");
  // get the text related parts
  // this selects the alphabet of the text motif editor
  this.text_alphabet = this.container.querySelector("select.motif_text_alphabet");
  // this surrounds the text editor components
  this.text_surround = this.container.querySelector("div.motif_text");
  // hidden input field where the motifs are written
  this.text_hin = this.text_surround.querySelector("input");
  // the div that constrains the editor
  this.text_div = this.text_surround.querySelector("div");
  // the text input
  this.text_area = this.text_surround.querySelector("textarea");
  // the span where the text is replicated with additional formatting
  this.text_backdrop = this.text_surround.querySelector("span");
  this.text_backdrop.innerHTML = "";
  // get the file related parts
  this.file_surround = this.container.querySelector("span.motif_file");
  this.file_indicator = this.file_surround.querySelector("span.indicator");
  this.file_input = this.file_surround.querySelector("input");
  this.file_popup = this.file_surround.querySelector("div.popup");
  // disable alphabets that are not allowed
  for (i = 0; i < this.text_alphabet.options.length; i++) {
    alphabet_enabled = this.options["alphabets"][this.text_alphabet.options[i].value];
    if (typeof alphabet_enabled === "boolean") {
      this.text_alphabet.options[i].disabled = !alphabet_enabled;
    } else {
      this.text_alphabet.options[i].disabled = true;
    }
  }
  // check that the seleted alphabet is not disabled
  if (this.text_alphabet.options[this.text_alphabet.selectedIndex].disabled) {
    for (i = 0; i < this.text_alphabet.options.length; i++) {
      if (!this.text_alphabet.options[i].disabled) {
        this.text_alphabet.options[i].selected = true;
        break;
      }
    }
    if (i == this.text_alphabet.options.length) {
      throw new Error("No alphabets were allowed!");
    }
  }

  // create the popup
  this.popup = document.createElement("canvas");
  this.popup.className = "pop_logo";
  document.getElementsByTagName("body")[0].appendChild(this.popup);
  // activate motif editor
  this._source_update();
  this._text_alphabet_update();
  // add event listeners
  me = this;
  // detect changes in the motif source selection
  this.source.addEventListener("change", function() { me._source_update(); }, false);
  // detect changing of the uploaded file
  this.file_input.addEventListener("change", function(e) { me._file_update(); }, false);
  // detect changes in the alphabet selection for the text motif input
  this.text_alphabet.addEventListener("change", function() { me._text_alphabet_update(); }, false);
  // detect typing or pasting into motif text area
  this.text_area.addEventListener('input', function() { me._text_update(); }, false);
  // detect which text motif the mouse is over
  this.text_div.addEventListener("mousemove", function(e) { me._text_mousemove(e); }, false);
  // show the logo popup when over the text box
  this.text_div.addEventListener("mouseover", function(e) { me._text_mouseover(e); }, false);
  // hide the logo popup when mouse is not over the text box
  this.text_div.addEventListener("mouseout", function (e) { me._text_mouseout(e); }, false);
};

MotifInput.prototype._text_mousemove = function(e) {
  "use strict";
  var now_time, me;
  // position the popup offset 5px right to the mouse pointer
  this.popup.style.left = (e.pageX + 5) + "px";
  this.popup.style.top = (e.pageY) + "px";
  // display the motif which the mouse is over
  this._update_popup(e.clientX, e.clientY);
};

MotifInput.prototype._text_mouseover = function(e) {
  toggle_class(this.popup, "mouseover", true);
};

MotifInput.prototype._text_mouseout = function (e) {
  toggle_class(this.popup, "mouseover", false);
};

MotifInput.prototype._file_update = function () {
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
    "begin": function(size) { me._file_begin(size); },
    "end": function (error_list) { me._file_end(error_list); },
    "progress": function (fraction) { me._file_progress(fraction); },
    "meta": function (info) { me._file_motif_meta(info); },
    "motif": function (motif) { me._file_motif(motif); }
  };
  this.file_parser = new MotifParser(handler);
  this.file_parser.process_blob(file);
};

MotifInput.prototype._file_begin = function (size) {
  substitute_classes(this.file_surround, ["warning", "error"], ["good"]);
  this.file_indicator.style.width = "0%";
  this.file_error_list = [];
};

MotifInput.prototype._file_end = function (error_list) {
  "use strict";
  var i, ul, li;
  this.file_indicator.style.width = "100%";
  if (error_list) this.file_error_list = this.file_error_list.concat(error_list);
  if (this.file_error_list.length > 0) {
    substitute_classes(this.file_surround, ["good", "warning"], ["error"]);
    this.file_popup.innerHTML = "";
    ul = document.createElement("ul");
    for (i = 0; i < this.file_error_list.length; i++) {
      li = document.createElement("li");
      li.appendChild(document.createTextNode(this.file_error_list[i]));
      ul.appendChild(li);
    }
    this.file_popup.appendChild(ul);
  } else {
    substitute_classes(this.file_surround, ["good", "warning", "error"], []);
  }
};

MotifInput.prototype._file_progress = function (fraction) {
  this.file_indicator.style.width = (fraction * 100) + "%";
};

MotifInput.prototype._file_motif_meta = function (info) {
  console.log(JSON.stringify(info));
  if (info["alphabet"] === "ACGT") {
    if (!this.options["alphabets"]["DNA"]) {
      this.file_error_list.push("DNA motifs are not allowed");
      substitute_classes(this.file_surround, ["good", "warning"], ["error"]);
    }
  } else if (info["alphabet"] === "ACDEFGHIKLMNPQRSTVWY") {
    if (!this.options["alphabets"]["PROTEIN"]) {
      this.file_error_list.push("Protein motifs are not allowed");
      substitute_classes(this.file_surround, ["good", "warning"], ["error"]);
    }
  } else {
    throw new Error("Unknown alphabet");
  }
};

MotifInput.prototype._file_motif = function (motif) {

};

MotifInput.prototype._text_alphabet_update = function() {
  "use strict";
  this.is_dna = (this.text_alphabet.value == "DNA" || this.text_alphabet.value == "RNA");
  if (this.is_dna) {
    this.alphabet = new Alphabet("ACGT");
  } else {
    this.alphabet = new Alphabet("ACDEFGHIKLMNPQRSTVWY");
  }
  this._text_update();
};

MotifInput.prototype._make_backdrop = function(simple_motif) {
  "use strict";
  var all, box, i, east, south, indicator;
  all = document.createElement("span");
  for (i = 0; i < simple_motif.tokens.length; i++) {
    if ((simple_motif.tokens[i].type & SimpleMotifTokEn.SPACE) !== 0) {
      all.appendChild(document.createTextNode(simple_motif.tokens[i].text));
    } else {
      box = document.createElement("span");
      box.className = "token";
      box.appendChild(document.createTextNode(simple_motif.tokens[i].text));
      if ((simple_motif.tokens[i].type & SimpleMotifTokEn.ERROR) !== 0) {
        box.className += "  error";
      } else if ((simple_motif.tokens[i].type & SimpleMotifTokEn.WARN) !== 0) {
        box.className += " warn";
      }
      east = ((simple_motif.tokens[i].type & SimpleMotifTokEn.EAST) !== 0);
      south = ((simple_motif.tokens[i].type & SimpleMotifTokEn.SOUTH) !== 0);
      if (east || south) {
        indicator = document.createElement("div");
        indicator.className = "indicator";
        indicator.className += (east ? " east" : " south");
        indicator.appendChild(document.createTextNode(simple_motif.tokens[i].indicator));
        box.appendChild(indicator);
      }
      all.appendChild(box);
    }
  }
  return all;
};

MotifInput.prototype._text_update = function() {
  "use strict";
  var nodes, text, line_starts, part, i, last, groups, box, bracket;
  var now_time, me;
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
  this.text_motifs = [];
  nodes = document.createElement("span");
  for (i = 0; i < groups.length; i++) {
    if (i == 0) {
      if (groups[0].start > 0) {
        nodes.appendChild(document.createTextNode(text.substring(0, groups[0].start)));
      }
    } else  {
      nodes.appendChild(document.createTextNode(text.substring(groups[i-1].end, groups[i].start)));
    }
    var tmotif = new SimpleMotif(text.substring(groups[i].start, groups[i].end), this.is_dna, i+1);
    box = document.createElement("div");
    box.className = "motif_box";
    box.appendChild(this._make_backdrop(tmotif));
    bracket = document.createElement("div");
    bracket.className = "motif_bracket_left";
    box.appendChild(bracket);
    bracket = document.createElement("div");
    bracket.className = "motif_bracket_right";
    box.appendChild(bracket);
    nodes.appendChild(box);
    this.text_motifs[i] = tmotif;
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
  this.text_hin.value = this._text_as_meme();
  this._index_active_regions();
  now_time = Date.now();
  me = this;
  if (this.update_timer != null) {
    clearTimeout(this.update_timer);
    this.update_timer = null;
  }
  if (now_time - this.last_update < 500) {
    this.update_timer = setTimeout(function() { me._update_popup(); }, 500 - (now_time - this.last_update));
  } else {
    this._update_popup(); 
    this.last_update = now_time;
  }
};

MotifInput.prototype._source_update = function() {
  "use strict";
  var match, classes;
  classes = this.container.className;
  if (/^(text|file|embed)$/.test(this.source.value)) {
    this.container.className = classes.replace(/(text|file|embed|db)/, this.source.value);
  } else { // db
    this.container.className = classes.replace(/(text|file|embed|db)/, "db");
  }
};

MotifInput.prototype._index_active_regions = function() {
  var error_boxes, motif_boxes, i, node;
  var y, prev_end_y, limits;
  motif_boxes = this.text_backdrop.querySelectorAll(".motif_box");

  this.text_motif_bounds = [];
  for (i = 0; i < motif_boxes.length; i++) {
    node = motif_boxes[i];
    y = 0;
    while (node != null && node != this.text_div) {
      y += node.offsetTop;
      node = node.offsetParent;
    }
    if (i > 0) {
      this.text_motif_bounds[i-1] = ((y - prev_end_y) / 2) + prev_end_y;
    }
    prev_end_y = y + motif_boxes[i].offsetHeight;
  }
}

MotifInput.prototype._update_popup = function(x, y) {
  "use strict";
  var rel_box, rel_y, motif;
  var imin, imax, imid;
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
  if (this.text_motifs.length == 0) {
    motif = null;
  } else {
    // binary search for closest motif
    imin = 0;
    imax = this.text_motifs.length - 1;
    while (imin < imax) {
      imid = imin + Math.floor((imax - imin) / 2);
      // note imid < imax
      if (this.text_motif_bounds[imid] < rel_y) {
        imin = imid + 1;
      } else {
        imax = imid;
      }
    }
    motif = this.text_motifs[imin];
  }
  // draw closest motif
  if (motif != null) {
    if (motif != this.displayed_motif) {
      if (Date.now() - this.last_update > 400) {
        draw_logo_on_canvas(logo_1(this.alphabet, "", 
              MotifUtils.as_pspm(motif)), this.popup, false, 0.5);
      }
      this.displayed_motif = motif;
    }
  }
  toggle_class(this.popup, "logo_exists", motif != null);
};

MotifInput.prototype._text_as_meme = function() {
  var i, out, motif, pspm;
  out = "";
  for (i = 0; i < this.text_motifs.length; i++) {
    motif = this.text_motifs[i];
    pspm = MotifUtils.as_pspm(motif);
    out += pspm.as_meme({"with_header": (i === 0)});
  }
  return out;
};

