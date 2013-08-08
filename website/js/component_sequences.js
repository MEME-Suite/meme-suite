var FastaDBH = function (container, indicator, popup, options) {
  "use strict";
  this.container = container;
  this.indicator = indicator;
  this.popup = popup;
  this.configure(options);
  this._reset();
};

FastaDBH.prototype.clear_indicators = function() {
  "use strict";
  this.popup.innerHTML = "";
  this.indicator.style.width = "0%";
  substitute_classes(this.container, ["good", "error", "warning"], []);
};

FastaDBH.prototype.configure = function (options) {
  if (typeof options === "undefined") {
    options = {};
  }
  this.expect_dna = (options["dna"] == true);
  this.expect_protein = (options["protein"] == true);
  this.allow_lc = (options["uc"] != true);
  this.allow_mask = (options["mask"] == true);
  this.allow_ambig = (options["ambigs"] == true);
  this.allow_gap = (options["gaps"] == true);
};

FastaDBH.prototype._reset = function () {
  "use strict";
  this.clear_indicators();
  this.update_timer = null;

  this.frac_processed = 0;
  this.alphabet = FastaDB.ALPH_PROTEIN;
  this.file_warning = false;
  this.file_error = false;

  this.update_needed = false;

  this.file_type = 0;
  this.sequence_count = -1;

  this.enc_error = 0;
  this.enc_missing = 0;
  this.enc_not_compact = 0;
  this.enc_illegal = 0;
  this.enc_nul = [0, 0, 0, 0];

  this.pre_start_line = -1;
  this.pre_end_line = -1;
  this.pre_count = 0;

  this.miss_ids = [];

  this.dup_ids = [];

  this.long_seqs = [];
  this.short_seqs = [];

  this.data_err = 0;
  this.data_err_seq = 0;
  this.data_seq_line = -1;

  this.data_gap_count = 0;
  this.data_gap_letters = {};
  this.data_gap_lines = [];

  this.data_ambig_count = 0;
  this.data_ambig_letters = {};
  this.data_ambig_lines = [];

  this.data_mask_count = 0;
  this.data_mask_letters = {};
  this.data_mask_lines = [];

  this.data_lc_count = 0;
  this.data_lc_letters = {};
  this.data_lc_lines = [];

  this.data_non_alpha = 0;
  this.data_non_alpha_lines = [];

  this.comment_line = [];

  this.warned_file_size = 0;
  this.chev_lines = [];
  this.spaced_lines = [];
  this.id_lines = [];
  this.desc_lines = [];

  this.weights_count = 0;
  this.weights_lines = [];
  this.garbage_lines = [];

};

FastaDBH.prototype._warn = function () {
  "use strict";
  if (!this.file_warning) {
    substitute_classes(this.container, ["good"], ["warning"]);
    this.file_warning = true;
    //var evt = document.createEvent("CustomEvent");
    //evt.initCustomEvent("FastaWarn", true, true, null);
    //this.control.dispatchEvent(evt);
  }
};

FastaDBH.prototype._error = function () {
  "use strict";
  if (!this.file_error) {
    substitute_classes(this.container, ["good", "warning"], ["error"]);
    this.file_warning = true;
    this.file_error = true;
    //var evt = document.createEvent("CustomEvent");
    //evt.initCustomEvent("FastaError", true, true, null);
    //this.control.dispatchEvent(evt);
  }
};

FastaDBH.prototype._add_msg_row = function (table, is_error, message, reasons) {
  "use strict";
  var row, cell, i, ul, li;
  row = table.insertRow(table.rows.length);
  row.className = (is_error ? "error" : "warning");
  cell = row.insertCell(row.cells.length);
  cell.appendChild(document.createTextNode(is_error ? "\u2718" : "\u26A0"));
  cell = row.insertCell(row.cells.length);
  cell.appendChild(document.createTextNode(message));
  if (typeof reasons !== "undefined") {
    ul = document.createElement("ul");
    for (i = 0; i < reasons.length; i++) {
      li = document.createElement("li");
      li.appendChild(document.createTextNode(reasons[i]));
      ul.appendChild(li);
    }
    cell.appendChild(ul);
  }
};

FastaDBH.prototype._lines_to_str = function(lines, max_count, 
    format_single, format_many) {
  "use strict";
  var i, lines_str;
  lines_str = (lines[0] + 1);
  if (lines.length > 1) {
    if (lines.length <= max_count) {
      for (i = 1; i < lines.length - 1; i++) {
        lines_str += ", " + (lines[i] + 1);
      }
      lines_str += " and " + (lines[i] + 1);
    } else {
      for (i = 1; i < max_count; i++) {
        lines_str += ", " + (lines[i] + 1);
      }
      lines_str += ", ...";
    }
  }
  if (arguments.length == 4) {
    return (lines.length == 1 ? format_single : format_many).replace("COUNT", 
      lines.length).replace("LINES", lines_str);
  } else {
    return lines_str;
  }
};

FastaDBH.prototype._update_display = function () {
  "use strict";
  var table, sum_enc_nul, enc_type, reasons, reason, help;
  var fasta_analysis, alphabet_name, letters;
  
  this.indicator.style.width = (this.frac_processed * 100) + "%";

  if (!this.update_needed) return;

  table = document.createElement("table");

  if (this.warned_file_size > 0) {
    this._add_msg_row(table, false, "Large file size (" + 
        (Math.round(this.warned_file_size / (1<<20) )) + "MB)");
  }
  help = " - re-save as plain text; either Unicode UTF-8 (no Byte Order Mark) or ASCII";
  fasta_analysis = false;
  switch (this.file_type) {
  case FastaDB.UTF_16_LE:// fall through
  case FastaDB.UTF_16_BE:// fall through
  case FastaDB.UTF_32_LE: // fall through
  case FastaDB.UTF_32_BE:
    this._add_msg_row(table, true, "Bad encoding \"" + FastaDB.ENCODINGS[this.file_type] + "\"" + help);
    fasta_analysis = true;
    break;
  case FastaDB.RICH_TEXT:
    this._add_msg_row(table, true, "Bad format \"Rich Text\"" + help);
    break;
  case FastaDB.MS_WORD_DOC:
    this._add_msg_row(table, true, "Bad format \"Microsoft Word Document\"" + help);
    break;
  case FastaDB.MS_OOXML:
    this._add_msg_row(table, true, "Bad format \"Microsoft Office Document\"" + help);
    break;
  case FastaDB.UTF_8: // fall through
  default: 
    sum_enc_nul = this.enc_nul[0] + this.enc_nul[1] + this.enc_nul[2] + this.enc_nul[3];
    // first try to determin the encoding by the layout of null bytes
    enc_type = 0;
    if (sum_enc_nul > 10) {
      // cutoff to eliminate most false positives
      if (this.enc_nul[0] == 0 && this.enc_nul[1] > 0 && this.enc_nul[2] > 0 && this.enc_nul[3] > 0) {
        enc_type = FastaDB.UTF_32_LE;
      } else if (this.enc_nul[0] > 0 && this.enc_nul[1] > 0 && this.enc_nul[2] > 0 && this.enc_nul[3] == 0) {
        enc_type = FastaDB.UTF_32_BE;
      } else if (this.enc_nul[0] == 0 && this.enc_nul[1] > 0 && this.enc_nul[2] == 0 && this.enc_nul[3] > 0) {
        enc_type = FastaDB.UTF_16_LE;
      } else if (this.enc_nul[0] > 0 && this.enc_nul[1] == 0 && this.enc_nul[2] > 0 && this.enc_nul[3] == 0) {
        enc_type = FastaDB.UTF_16_BE;
      }
    }
    if (enc_type !== 0) {
      // we guessed this encoding from the null byte layout
      this._add_msg_row(table, true, "Bad encoding \"" + FastaDB.ENCODINGS[enc_type] + "\"" + help);
      fasta_analysis = true;
    } else if (sum_enc_nul > 0) {
      // we either had too little to guess about or none of the
      // UTF multibyte patterns matched so it's probably some binary format
      this._add_msg_row(table, true, "Bad format \"unknown binary format\"" + help);
    } else if (this.enc_error > 0) {
      // No null bytes so this is probably a text format, thing is it doesn't
      // look like UTF-8 encoding... let me count the ways...
      reasons = [];
      if (this.enc_missing > 1) {
        reasons.push("Found " + this.enc_missing + 
            " incomplete code units");
      } else if (this.enc_missing == 1) {
        reasons.push("Found a incomplete code unit");
      }
      if (this.enc_not_compact > 1) {
        reasons.push("Found " + this.enc_not_compact + 
            " code points that were not in their most compact form");
      } else if (this.enc_not_compact == 1) {
        reasons.push("Found a code point that was not in it's most compact form");
      }
      if (this.enc_illegal > 1) {
        reasons.push("Found " + this.enc_illegal + " invalid UTF-8 bytes, either 0xFE or 0xFF");
      } else if (this.enc_illegal == 1) {
        reasons.push("Found an invalid UTF-8 byte, either 0xFE or 0xFF");
      }
      // report anything else that indicates it's not UTF-8
      this._add_msg_row(table, true, "Bad encoding" + help, reasons);
      fasta_analysis = true;
    } else if (this.file_type == FastaDB.UTF_8) {
      // no UTF-8 encoding errors but we do have a byte order mark...
      this._add_msg_row(table, true, "Unsupported UTF-8 byte order mark - " +
          "configure your editor to save without Byte Order Marks");
      fasta_analysis = true;
    } else {
      // no UTF-8 errors, no BOM, we're good to go on the FASTA analysis
      fasta_analysis = true;
    }
  }

  if (fasta_analysis) {
    if (this.sequence_count === 0) {
      this._add_msg_row(table, true, "No sequences found");
    } else {
      switch (this.alphabet) {
        case FastaDB.ALPH_UNKNOWN:
          break;
        case FastaDB.ALPH_DNA:
          if (this.expect_protein) {
            this._add_msg_row(table, false, "Sequences look like DNA but protein was expected.");
          }
          break;
        case FastaDB.ALPH_PROTEIN:
          if (this.expect_dna) {
            this._add_msg_row(table, false, "Sequences look like protein but DNA was expected.");
          }
          break;
        default:
          throw new Error("Unknown alphabet!");
      }
    }

    if (this.pre_count > 0) {
      reason = "";
      if (this.pre_count > 1) {
        reason = "Found " + this.pre_count + " non-whitespace characters on "; 
        if (this.pre_start_line != this.pre_end_line) {
          reason += " lines " + (this.pre_start_line + 1) + " to " + (this.pre_end_line + 1);
        } else {
          reason += " line " + (this.pre_start_line + 1);
        }
      } else {
        reason = "Found a non-whitespace character on line " + (this.pre_start_line + 1); 
      }
      this._add_msg_row(table, true, "Text before sequences start", [reason]);
    }

    if (this.weights_count > 0) {
      if (this.weights_count == 1) {
        reason = "Found a sequence weight that was not in the correct " +
          "range (0 < weight \u2264 1) on line " + (this.weights_lines[0] + 1);
      } else {
        reason = "Found " + this.weights_count + " sequences weights that " +
          "were not in the correct range (0 < weight \u2264 1) on ";
        reason += this._lines_to_str(this.weights_lines, 10, "line LINES", "lines LINES");
      }
      this._add_msg_row(table, true, "Sequence weights out of range", [reason]);
    }

    if (this.garbage_lines.length > 0) {
      reason = this._lines_to_str(this.garbage_lines, 10, 
          "Found text following sequence weights that was not part of a sequence on line LINES",
          "Found COUNT lines of text following sequences weights that was not part of a sequence on lines LINES");
      this._add_msg_row(table, true, "Text following sequence weights", [reason]);
    }

    if (this.miss_ids.length > 0) {
      reason = this._lines_to_str(this.miss_ids, 10, 
          "Missed a sequence identifier on line LINES", 
          "Missed COUNT sequence identifiers on lines LINES");
      this._add_msg_row(table, true, "Sequence identifier missing - all sequences must have identifiers", [reason]);
    }

    if (this.dup_ids.length > 0) {
      reason = this._lines_to_str(this.dup_ids, 10,
        "Found a duplicate sequence identifier on line LINES",
        "Found COUNT duplicated sequence identifiers on lines LINES");
      this._add_msg_row(table, true, "Sequence identifier duplicated - identifiers must be unique", [reason]);
    }
    if (this.long_seqs.length > 0 || this.short_seqs.length > 0) {
      reasons = [];
      if (this.short_seqs.length > 0) {
        reason = this._lines_to_str(this.short_seqs, 10,
          "Found a sequence shorter than the minimum allowed length on line LINES",
          "Found COUNT sequences shorter than the minimum allowed length on lines LINES");
        reasons.push(reason);
      }
      if (this.long_seqs.length > 0) {
        reason = this._lines_to_str(this.long_seqs, 10,
          "Found a sequence longer than the maximum allowed length on line LINES",
          "Found COUNT sequences longer than the maximum allowed length on lines LINES");
        reasons.push(reason);
      }
      this._add_msg_row(table, true, "Sequence length out of bounds", reasons);
    }
    if (this.data_err > 0) {
      reasons = [];
      if (this.expect_dna) {
        alphabet_name = "DNA alphabet";
      } else if (this.expect_protein) {
        alphabet_name = "protein alphabet";
      } else {
        alphabet_name = "DNA or protein alphabets";
      }

      reasons.push("Total of " + this.data_err + " bad characters in " +
          this.data_err_seq + " sequences");
      if (this.data_gap_count > 0) {
        letters = Object.keys(this.data_gap_letters).join("");
        letters = (letters.length > 1 ? "\"" + letters + "\"" : "'" + letters + "'");
        if (this.data_gap_count == 1) {
          reason = "Found a disallowed gap character " + letters +
            " on line " + (this.data_gap_lines[0] + 1);
        } else {
          reason = "Found " + this.data_gap_count + " disallowed gap " +
            "characters " + letters + " on " + this._lines_to_str(
                this.data_gap_lines, 10, "line LINES", "lines LINES");
        }
        reasons.push(reason);
      }
      if (this.data_ambig_count > 0) {
        letters = Object.keys(this.data_ambig_letters).join("");
        letters = (letters.length > 1 ? "\"" + letters + "\"" : "'" + letters + "'");
        if (this.data_ambig_count == 1) {
          reason = "Found a disallowed ambiguous character " + letters + 
            " on line " + (this.data_ambig_lines[0] + 1);
        } else {
          reason = "Found " + this.data_ambig_count + " disallowed ambiguous " +
            "characters " + letters + " on " + this._lines_to_str(
                this.data_mask_lines, 10, "line LINES", "lines LINES");
        }
        reasons.push(reason);
      } 
      if (this.data_mask_count > 0) {
        letters = Object.keys(this.data_mask_letters).join("");
        letters = (letters.length > 1 ? "\"" + letters + "\"" : "'" + letters + "'");
        if (this.data_mask_count == 1) {
          reason = "Found a disallowed masking character " + letters +
            " on line " + (this.data_mask_lines[0] + 1);
        } else {
          reason = "Found " + this.data_mask_count + " disallowed masking " +
            "characters " + letters + " on " + this._lines_to_str(
                this.data_mask_lines, 10, "line LINES", "lines LINES");
        }
        reasons.push(reason);
      }
      if (this.data_lc_count > 0) {
        letters = Object.keys(this.data_lc_letters).join("");
        letters = (letters.length > 1 ? "\"" + letters + "\"" : "'" + letters + "'");
        if (this.data_lc_count == 1) {
          reason = "Found a disallowed lowercase character " + letters +
            " on line " + (this.data_lc_lines[0] + 1);
        } else {
          reason = "Found " + this.data_lc_count + " disallowed lowercase " +
            "characters " + letters + " on " + this._lines_to_str(
                this.data_lc_lines, 10, "line LINES", "lines LINES");
        }
        reasons.push(reason);
      }
      if (this.data_non_alpha > 0) {
        if (this.data_non_alpha == 1) {
          reason = "Found a character not in the " + alphabet_name + " on ";
        } else {
          reason = "Found " + this.data_non_alpha + " characters not in the " + 
            alphabet_name + " on ";
        }
        reason += this._lines_to_str(this.data_non_alpha_lines, 10,
            "line LINES", "lines LINES");
        reasons.push(reason);
      }

      this._add_msg_row(table, true, "Sequence contains bad characters", reasons);
    }

    if (this.comment_line.length > 0) {
      reason = this._lines_to_str(this.comment_line, 10,
          "Found a comment on line LINES",
          "Found COUNT comments on lines LINES");
      this._add_msg_row(table, true, "Unsupported comments - comment lines " +
          "must be removed", [reason]);
    }

    if (this.chev_lines.length > 0) {
      reason = this._lines_to_str(this.chev_lines, 10, 
          "Found a line (LINES) containing a \">\" which is not at the begining",
          "Found COUNT lines containing a \">\" which is not at the beginning of the line, see lines LINES");
      this._add_msg_row(table, false, "Potential malformed sequence start", [reason]);
    }
    if (this.spaced_lines.length > 0) {
      reason = this._lines_to_str(this.spaced_lines, 10, 
          "Found odd spacing in the middle of sequence data on line LINES",
          "Found odd spacing on COUNT lines in the middle of sequence data, see LINES");
      this._add_msg_row(table, false, "Malformed sequence", [reason]);
    }

    if (this.id_lines.length > 0) {
      reason = this._lines_to_str(this.id_lines, 10, 
          "Found a sequence with a long identifier on line LINES",
          "Found COUNT sequences with long identifiers, see LINES");
      this._add_msg_row(table, false, "Long sequence identifier", [reason]);
    }

    if (this.desc_lines.length > 0) {
      reason = this._lines_to_str(this.desc_lines, 10, 
          "Found a sequence with a long description on line LINES",
          "Found COUNT sequences with long descriptions, see LINES");
      this._add_msg_row(table, false, "Long sequence description", [reason]);
    }
  }
  
  this.popup.innerHTML = "";
  this.popup.appendChild(table);

};

FastaDBH.prototype.progress = function (frac_processed, alphabet) {
  "use strict";
  this.frac_processed = frac_processed;
  if (this.alphabet != alphabet) {
    this.alphabet = alphabet;
    this.update_needed = true;
  }
};

FastaDBH.prototype.begin = function () {
  "use strict";
  var me;
  this._reset();
  substitute_classes(this.container, [], ["good"]);
  if (this.update_timer) clearInterval(this.update_timer);
  me = this; // reference 'this' inside closure
  this.update_timer = setInterval(function () { me._update_display();}, 100);
  //var evt = document.createEvent("CustomEvent");
  //evt.initCustomEvent("FastaBeginCheck", true, true, null);
  //this.control.dispatchEvent(evt);
};

FastaDBH.prototype.end = function (alphabet) {
  "use strict";
  if (this.update_timer) {
    clearInterval(this.update_timer);
    this.update_timer = null;
  }
  if (this.expect_dna && alphabet == FastaDB.ALPH_PROTEIN) {
    this._warn();
  } else if (this.expect_protein && alphabet == FastaDB.ALPH_DNA) {
    this._warn();
  }
  this.update_needed = true;
  this._update_display();
  if (!this.file_warning && !this.file_error) {
    substitute_classes(this.container, ["good", "warning", "error"], []);
  }
  //var evt = document.createEvent("CustomEvent");
  //evt.initCustomEvent("FastaEndCheck", true, true, 
  //    {"warn": this.warn, "error": this.error, "alphabet": this.alphabet});
  //this.control.dispatchEvent(evt);
};

FastaDBH.prototype.magic_no = function (file_type) {
  "use strict";
  this._error();
  this.file_type = file_type;
  this.update_needed = true;
};

FastaDBH.prototype.invalid_encoding = function (byte_offset,
    error_type) {
  "use strict";
  this._error();
  switch(error_type) {
    case FastaDB.ENCODE_MISSING:
      this.enc_missing++;
      break;
    case FastaDB.ENCODE_NOT_COMPACT:
      this.enc_not_compact++;
      break;
    case FastaDB.ENCODE_ILLEGAL:
      this.enc_illegal++;
      break;
    case FastaDB.ENCODE_NUL:
      this.enc_nul[byte_offset % 4]++;
      break;
  }
  this.enc_error++;
  this.update_needed = true;
};

FastaDBH.prototype.bad_pre_seqs = function (byte_offset, line,
    column, type, character) {
  "use strict";
  this._error();
  if (this.pre_start_line == -1) this.pre_start_line = line;
  this.pre_end_line = line;
  this.pre_count++;
  this.update_needed = true;
};

FastaDBH.prototype.missing_seq_id = function (byte_offset, line) {
  "use strict";
  this._error();
  this.miss_ids.push(line);
  this.update_needed = true;
};

FastaDBH.prototype.dup_seq_name = function (byte_offset, line,
    seq_name, dup_byte_offset, dup_line) {
  "use strict";
  this._error();
  this.dup_ids.push(line);
  this.update_needed = true;
};

FastaDBH.prototype.bad_seq_data = function (byte_offset, line,
    column, seq_line, seq_name, seq_offset, type, character) {
  "use strict";
  var lines;
  this._error();
  this.data_err++;
  if ((type & FastaDB.FASTA_ALPHA) !== 0) {
    if (!this.allow_gap && (type & FastaDB.FASTA_GAP) != 0) {
      this.data_gap_count++;
      this.data_gap_letters[character] = true;
      lines = this.data_gap_lines;
    } else if (!this.allow_ambig && (type & FastaDB.FASTA_AMBIG) != 0) {
      this.data_ambig_count++;
      this.data_ambig_letters[character] = true;
      lines = this.data_ambig_lines;
    } else if (!this.allow_mask && (type & FastaDB.FASTA_MASK) != 0) {
      this.data_mask_count++;
      this.data_mask_letters[character] = true;
      lines = this.data_mask_lines;
    } else if (!this.allow_lc && (type & FastaDB.FASTA_LC) != 0) {
      this.data_lc_count++;
      this.data_lc_letters[character] = true;
      lines = this.data_lc_lines;
    } else {
      throw new Error("Should not get here");
    }
  } else {
    lines = this.data_non_alpha_lines;
    this.data_non_alpha++;
  }
  if (lines.length === 0 || lines[lines.length-1] < line) {
    lines.push(line);
  }
  if (this.data_seq_line != seq_line) {
    this.data_err_seq++;
    this.data_seq_line = seq_line;
  }
};

FastaDBH.prototype.bad_seq_len = function (byte_offset, line,
    seq_name, seq_length, is_too_long) {
  "use strict";
  this._error();
  if (is_too_long) {
    this.long_seqs.push(line);
  } else {
    this.short_seqs.push(line);
  }
  this.update_needed = true;
};

FastaDBH.prototype.bad_weight = function (byte_offset, line, column, weight_text) {
  "use strict";
  this._error();
  this.weights_count++;
  if (this.weights_lines.length === 0 || this.weights_lines[this.weights_lines.length-1] < line) {
    this.weights_lines.push(line);
  }
  this.update_needed = true;
};

FastaDBH.prototype.bad_post_weights = function (byte_offset, line, column, type, character) {
  "use strict";
  this._error();
  if (this.garbage_lines.length === 0 || this.garbage_lines[this.garbage_lines.length-1] < line) {
    this.garbage_lines.push(line);
  }
  this.update_needed = true;
};

FastaDBH.prototype.comment = function (byte_offset, line) {
  "use strict";
  this._error();
  this.comment_line.push(line);
  this.update_needed = true;
};

FastaDBH.prototype.seq_count = function (count) {
  "use strict";
  // strictly speaking a sequence count of zero is an error but it just seems
  // rude to tell the user they've done something wrong before they've done 
  // anything at all.
  //if (count === 0) this._error();
  this.sequence_count = count;
  this.update_needed = true;
};

FastaDBH.prototype.warn_size = function (file_size) {
  "use strict";
  this._warn();
  this.warned_file_size = file_size;
  this.update_needed = true;
};

FastaDBH.prototype.warn_chevron = function (byte_offset, line,
    column) {
  "use strict";
  this._warn();
  if (this.chev_lines.length === 0 || this.chev_lines[this.chev_lines.length-1] < line) {
    this.chev_lines.push(line);
  }
  this.update_needed = true;
};

FastaDBH.prototype.warn_id_len = function (byte_offset, line,
    seq_name) {
  "use strict";
  this._warn();
  this.id_lines.push(line);
};

FastaDBH.prototype.warn_desc_len = function (byte_offset, line,
    seq_name, desc_len) {
  "use strict";
  this._warn();
  this.desc_lines.push(line);
};


FastaDBH.prototype.warn_space = function (byte_offset, line,
    column, seq_line, seq_name, seq_offset) {
  "use strict";
  this._warn();
  if (this.spaced_lines.length === 0 || this.spaced_lines[this.spaced_lines.length-1] < line) {
    this.spaced_lines.push(line);
  }
  this.update_needed = true;
};

var SequenceInput = function(container, text_area, text_backdrop, text_dbh,
    file_input, file_dbh, db_listing, db_version) {
  "use strict";
  this.container = container;
  this.text_area = text_area;
  this.text_backdrop = text_backdrop;
  this.text_dbh = text_dbh;
  this.file_input = file_input;
  this.file_dbh = file_dbh;
  this.db_listing = db_listing;
  this.db_version = db_version;
  this.source = "file";
  this.parser = null;
  this.timer = null;
};

SequenceInput.prototype.set_source = function(source) {
  "use strict";
  var id;
  if (/^\d+$/.test(source)) {
    id = parseInt(source, 10);
    source = "db";
  }
  substitute_classes(this.container, ["text", "file", "embed", "db"], [source]);
  this.source = source;
  if (this.parser) this.parser.cancel();
  if (source == "text") {
    this.text_validate();
  } else if (source == "file") {
    this.file_validate();
  } else if (source == "db") {
    this.load_listings(id);
  }
};

SequenceInput.prototype.text_validate = function() {
  var fasta_options = {};
  var file;
  if (this.parser) this.parser.cancel();
  if (this.text_area.value.length == 0) {
    this.text_dbh.clear_indicators();
    return;
  }
  file = new Blob([this.text_area.value], {"type": "text\/plain"});
  this.text_dbh.configure(fasta_options);
  this.parser = new FastaDB(this.text_dbh, fasta_options);
  this.parser.process_blob(file);
};

SequenceInput.prototype.text_update = function() {
  "use strict";
  var nodes, me;
  nodes = document.createTextNode(this.text_area.value);
  if (this.text_backdrop.firstChild) {
    this.text_backdrop.replaceChild(nodes, this.text_backdrop.firstChild);
  } else {
    this.text_backdrop.appendChild(nodes);
  }
  if (this.source == "text") {
    if (this.timer) window.clearTimeout(this.timer);
    me = this;
    this.timer = window.setTimeout(function() {
      me.timer = null;
      me.text_validate();
    }, 300);
  }
};

SequenceInput.prototype.file_validate = function() {
  var fasta_options = {};
  var file;
  if (this.parser) this.parser.cancel();
  if (!(file = this.file_input.files[0])) {
    this.file_dbh.clear_indicators();
    return;
  }
  this.file_dbh.configure(fasta_options);
  this.parser = new FastaDB(this.file_dbh, fasta_options);
  this.parser.process_blob(file);
};

SequenceInput.prototype.file_update = function() {
  "use strict";
  if (this.source == "file") {
    this.file_validate();
  }
};

SequenceInput.prototype.load_listings = function(category_id) {
  "use strict";
  var request, url, i, self, list, optgroup;
  // so we can access in the inner function
  self = this;
  list = this.db_listing;
  // disable until update completes
  list.disabled = true;
  optgroup = list.getElementsByTagName("optgroup")[0];
  // clear previous values
  while (optgroup.childNodes.length > 0) {
    optgroup.removeChild(optgroup.lastChild);
  }
  // now send the request
  url = "../db/sequences?category=" + category_id;
  request = new XMLHttpRequest();
  request.addEventListener("load", function(evt) {
    var xml_doc, listings, all_l, listing, i, id, name, alphabets;
    xml_doc = request.responseXML;
    listings = xml_doc.firstChild;
    // add the other options
    all_l = listings.getElementsByTagName("l");
    for (i = 0; i < all_l.length; i++) {
      listing = all_l[i];
      id = listing.getAttribute("i");
      name = listing.getAttribute("n");
      //alphabets = listing.getAttribute("a");
      optgroup.appendChild(new Option(name, id));
    }
    // re-enable the list
    list.disabled = false;
    if (list.value) {
      self.load_versions(parseInt(list.value, 10));
    }
  }, false);
  request.open("GET", url, true);
  request.send();
};

SequenceInput.prototype.load_versions = function(listing_id) {
  "use strict";
  var request, url, i, list, optgroup;
  // so we can access in the inner function
  list = this.db_version;
  // disable until update completes
  list.disabled = true;
  optgroup = list.getElementsByTagName("optgroup")[0];
  // clear previous values
  while (optgroup.childNodes.length > 0) {
    optgroup.removeChild(optgroup.lastChild);
  }
  // now send the request
  url = "../db/sequences?listing=" + listing_id;
  request = new XMLHttpRequest();
  request.addEventListener("load", function(evt) {
    var xml_doc, versions, all_v, version, i, id, name, alphabets;
    xml_doc = request.responseXML;
    versions = xml_doc.firstChild;
    // add the other options
    all_v = versions.getElementsByTagName("v");
    for (i = 0; i < all_v.length; i++) {
      version = all_v[i];
      id = version.getAttribute("i");
      name = version.getAttribute("n");
      //alphabets = version.getAttribute("a");
      optgroup.appendChild(new Option(name, id));
    }
    // re-enable the list
    list.disabled = false;
  }, false);
  request.open("GET", url, true);
  request.send();
};

SequenceInput.prototype.validate = function() {
  return true; //TODO stub
};

SequenceInput.activate = function(container) {
  var fasta_options = {};
  var source;
  var text_surround, text_indicator, text_control, text_area, text_backdrop, text_popup;
  var file_surround, file_indicator, file_input, file_popup;
  var text_dbh, file_dbh;
  var db_listing, db_version;
  var controler;
  // make sure this hasn't been activated yet
  if (/\bactive\b/.test(container.className)) throw new Error("Already activated!");
  // lookup relevent components
  source = container.querySelector(".sequence_source");
  // get the text related parts
  text_surround = container.querySelector("div.sequence_text");
  text_indicator = text_surround.querySelector("span.indicator");
  text_control = text_surround.querySelector(".editor");
  text_area = text_control.querySelector("textarea");
  text_backdrop = text_control.querySelector("span");
  text_popup = text_surround.querySelector("div.popup");
  // get the file related parts
  file_surround = container.querySelector("span.sequence_file");
  file_indicator = file_surround.querySelector("span.indicator");
  file_input = file_surround.querySelector("input");
  file_popup = file_surround.querySelector("div.popup");
  // get the database related parts
  db_listing = container.querySelector("select.sequence_db.listing");
  db_version = container.querySelector("select.sequence_db.version");
  // setup
  text_dbh = new FastaDBH(text_surround, text_indicator, text_popup, fasta_options);
  file_dbh = new FastaDBH(file_surround, file_indicator, file_popup, fasta_options);

  controler = new SequenceInput(container, text_area, text_backdrop, text_dbh,
      file_input, file_dbh, db_listing, db_version);
  controler.set_source(source.value);
  controler.text_update();
  controler.file_update();
  // add listeners
  source.addEventListener('change', function() {
    controler.set_source(source.value);
  }, false);
  // detect typing or pasting into motif text area
  text_area.addEventListener('input', function() {
    controler.text_update(); 
  }, false);
  // detect file changes
  file_input.addEventListener('change', function() {
    controler.file_update();
  }, false);
  // detect db changes
  if (db_listing != null) {
    db_listing.addEventListener('change', function() {
      controler.load_versions(parseInt(db_listing.value, 10));
    }, false);
  }
  return controler;
};
