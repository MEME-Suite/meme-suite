/******************************************************************************
 * Construct the manager of the loci input.
 ******************************************************************************/
var LociInput = function(container, options) {
  "use strict";
  var me, box;
  // make 'this' accessable in inner scopes
  me = this;
  // default BED options
  // store the parameters
  this.container = container;
  this.options = options;
  this.source = this.container.querySelector("select.loci_source");
  // get the file related parts
  this.file_surround = this.container.querySelector("span.loci_file");
  this.file_indicator = this.file_surround.querySelector("span.indicator");
  this.file_input = this.file_surround.querySelector("input");
  this.file_popup = this.file_surround.querySelector("div.popup");
  //this.file_dbh = new FIH(this.file_surround, this.file_indicator, this.file_popup, options, function() {
  //  me._fire_loci_checked_event();
  //});
  // create a list of submittable fields so we can disable the ones we are not using
  this.submittables = [this.file_input];
  // other things
  this.parser = null;
  this.timer = null;
  // initialise
  this._file_update();
  // add listeners
  // detect file changes
  this.file_input.addEventListener('change', function() {
    me._file_update();
  }, false);
  // detect form resets and reset properly
  if (this.source.form != null) {
    this.source.form.addEventListener("reset", function() {
      window.setTimeout(function () {
        me.reset();
      }, 50);
    }, false);
  }
};

/******************************************************************************
 *
 ******************************************************************************/
LociInput.prototype.check = function() {
  "use strict";
  var source, id, exists, handler, summary, alphabet;
  // find out what source we're using
  source = this.source.value;
  if (source == "noseq") return true;
  //  source == "file"
  exists = this.file_input.value.length > 0;
  handler = this.file_dbh;
  if (!exists) {
    alert("Please input " + this.options.field + ".");
    return false;
  }
  summary = handler.summary();
  if (summary.error) {
    alert("Please correct errors in the " + this.options.field + ".");
    return false;
  }
  if (summary.warning) {
    if (!confirm("There are warnings for the " + this.options.field + ". Continue anyway?")) {
      return false;
    }
  }
  return true;
};

/******************************************************************************
 *
 ******************************************************************************/
// Has this field changed from the default "reset" state.
LociInput.prototype.changed = function() {
  "use strict";
  var source;
  if (!this.source.options[this.source.selectedIndex].defaultSelected) return true;
  source = this.source.value;
  if (/^\d+$/.test(source)) source = "db";
  if (source == "text") {
    if (this.text_area.value.length != 0) return true;
  } else if (source == "file") {
    if (this.file_input.value.length != 0) return true;
  } else if (source == "db") {
    if (!this.db_listing.options[this.db_listing.selectedIndex].defaultSelected) return true;
    if (!this.db_version.options[this.db_version.selectedIndex].defaultSelected) return true;
  }
  return false;
};

/******************************************************************************
 *
 ******************************************************************************/
// reset the fields to a consistant state
LociInput.prototype.reset = function() {
  "use strict";
  var i, opt;
  if (this.parser) this.parser.cancel();
  this.parser = null;
  if (this.timer) window.clearTimeout(this.timer);
  this.timer = null;
  this.file_input.value = "";
  this.file_dbh.reset();
  this.text_area.value = "";
  this.text_dbh.reset();
  if (this.db_listing != null) this._clear_select(this.db_listing);
  if (this.db_version != null) this._clear_select(this.db_version);
  for (i = 0; i < this.source.options.length; i++) {
    opt = this.source.options[i];
    opt.selected = opt.defaultSelected;
  }
  this._source_update();
};

/******************************************************************************
 *
 ******************************************************************************/
LociInput.prototype.get_alphabets = function() {
  "use strict";
  var source, alphabet;
  source = this.source.value;
  if (/^\d+$/.test(source)) source = "db";
  if (source == "text") {
    return this.text_dbh.guess_alphabets();
  } else if (source == "file") {
    return this.file_dbh.guess_alphabets();
  } else if (source == "db") {
    return this.db_alphabets;
  } else if (source == "embed") {
    return this.embed_handler.guess_alphabets();
  }
  return [];
};


/******************************************************************************
 * Displays the name of an alphabet truncated to 5em width with the details
 * shown on mouseover within a popup.
 ******************************************************************************/
LociInput.prototype._show_alph_name = function() {
  "use strict";
  var i, alphabet;
  this.alph_info.innerHTML = "";
  var alphabets = this.get_alphabets();
  for (i = 0; i < alphabets.length; i++) {
    alphabet = alphabets[i];
    var name = document.createElement("div");
    name.className = "alph_name";
    name.appendChild(document.createTextNode(alphabet.toString()));
    var title = document.createElement("h4");
    title.appendChild(document.createTextNode(alphabet.toString()));
    var popup = document.createElement("div");
    popup.className = "popup";
    popup.appendChild(title);
    popup.appendChild(alphabet.as_table());
    var info = document.createElement("div");
    info.className = "alph_info";
    info.appendChild(name);
    info.appendChild(popup);
    this.alph_info.appendChild(info);
  }
}

/******************************************************************************
 *
 ******************************************************************************/
LociInput.prototype._source_update = function() {
  "use strict";
  var source, opt, id, i;
  if (this.prior_filter != null && this.prior_filter.checked &&
      /\bno_priors\b/.test(this.source.options[this.source.selectedIndex].className)) {
    // we can't keep the currently selected item so scan the other database entries looking for one we can select
    opt = this.source.querySelector("optgroup.db_options option:not(.no_priors)");
    if (opt == null) {
      // apparently there are no priors, oh well fallback on some other input
      opt = this.source.querySelector("option:not(.no_priors)");
    }
    if (opt != null) {
      this.source.selectedIndex = opt.index;
    } else {
      // our only choice is to turn off the filter
      this.prior_filter.checked = false;
    }
  }
  source = this.source.value;
  if (/^\d+$/.test(source)) {
    id = parseInt(source, 10);
    source = "db";
  }
  substitute_classes(this.container, ["noseq", "text", "file", "embed", "db"], [source]);
  for (i = 0; i < this.submittables.length; i++) {
    this.submittables[i].disabled = true;
  }
  if (this.parser) this.parser.cancel();
  if (source == "text") {
    this.text_area.disabled = false;
    this._text_validate();
  } else if (source == "file") {
    this.file_input.disabled = false;
    this._file_validate();
  } else if (source == "db") {
    // the db hidden inputs will be enabled by the _load_listings command
    this._load_listings(id);
  } else if (source == "embed") {
    this.embed_name.disabled = false;
    this.embed_data.disabled = false;
  }
  this._fire_loci_checked_event();
};

/******************************************************************************
 *
 ******************************************************************************/
LociInput.prototype._file_update = function() {
  "use strict";
  if (this.source.value == "file") {
    this._file_validate();
  }
};

/******************************************************************************
 *
 ******************************************************************************/
LociInput.prototype._file_validate = function() {
  var file;
  //if (this.parser) this.parser.cancel();
  //if (!(file = this.file_input.files[0])) {
  //  this.file_dbh.clear_indicators();
  //  substitute_classes(this.container, ["rna", "dna", "protein"], []);
  //  return;
 // }
  //this.file_dbh.configure(this.options);
  //var alphabets = (this.custom_alphabet != null ? [this.custom_alphabet] : this.alph_type.get_standard_alphabets());
  //this.parser = new FastaChecker(this.file_dbh, alphabets);
  //this.parser.process_blob(file);
};
