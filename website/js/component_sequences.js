var FastaDBH = function (container, indicator, popup, options) {
  "use strict";
  this.container = container;
  this.indicator = indicator;
  this.popup = popup;
  this.configure(options);
  this._reset();
};

FastaDBH.control_char_re = /[\0-\x1F\x7F-\x9F\xAD\u0378\u0379\u037F-\u0383\u038B\u038D\u03A2\u0528-\u0530\u0557\u0558\u0560\u0588\u058B-\u058E\u0590\u05C8-\u05CF\u05EB-\u05EF\u05F5-\u0605\u061C\u061D\u06DD\u070E\u070F\u074B\u074C\u07B2-\u07BF\u07FB-\u07FF\u082E\u082F\u083F\u085C\u085D\u085F-\u089F\u08A1\u08AD-\u08E3\u08FF\u0978\u0980\u0984\u098D\u098E\u0991\u0992\u09A9\u09B1\u09B3-\u09B5\u09BA\u09BB\u09C5\u09C6\u09C9\u09CA\u09CF-\u09D6\u09D8-\u09DB\u09DE\u09E4\u09E5\u09FC-\u0A00\u0A04\u0A0B-\u0A0E\u0A11\u0A12\u0A29\u0A31\u0A34\u0A37\u0A3A\u0A3B\u0A3D\u0A43-\u0A46\u0A49\u0A4A\u0A4E-\u0A50\u0A52-\u0A58\u0A5D\u0A5F-\u0A65\u0A76-\u0A80\u0A84\u0A8E\u0A92\u0AA9\u0AB1\u0AB4\u0ABA\u0ABB\u0AC6\u0ACA\u0ACE\u0ACF\u0AD1-\u0ADF\u0AE4\u0AE5\u0AF2-\u0B00\u0B04\u0B0D\u0B0E\u0B11\u0B12\u0B29\u0B31\u0B34\u0B3A\u0B3B\u0B45\u0B46\u0B49\u0B4A\u0B4E-\u0B55\u0B58-\u0B5B\u0B5E\u0B64\u0B65\u0B78-\u0B81\u0B84\u0B8B-\u0B8D\u0B91\u0B96-\u0B98\u0B9B\u0B9D\u0BA0-\u0BA2\u0BA5-\u0BA7\u0BAB-\u0BAD\u0BBA-\u0BBD\u0BC3-\u0BC5\u0BC9\u0BCE\u0BCF\u0BD1-\u0BD6\u0BD8-\u0BE5\u0BFB-\u0C00\u0C04\u0C0D\u0C11\u0C29\u0C34\u0C3A-\u0C3C\u0C45\u0C49\u0C4E-\u0C54\u0C57\u0C5A-\u0C5F\u0C64\u0C65\u0C70-\u0C77\u0C80\u0C81\u0C84\u0C8D\u0C91\u0CA9\u0CB4\u0CBA\u0CBB\u0CC5\u0CC9\u0CCE-\u0CD4\u0CD7-\u0CDD\u0CDF\u0CE4\u0CE5\u0CF0\u0CF3-\u0D01\u0D04\u0D0D\u0D11\u0D3B\u0D3C\u0D45\u0D49\u0D4F-\u0D56\u0D58-\u0D5F\u0D64\u0D65\u0D76-\u0D78\u0D80\u0D81\u0D84\u0D97-\u0D99\u0DB2\u0DBC\u0DBE\u0DBF\u0DC7-\u0DC9\u0DCB-\u0DCE\u0DD5\u0DD7\u0DE0-\u0DF1\u0DF5-\u0E00\u0E3B-\u0E3E\u0E5C-\u0E80\u0E83\u0E85\u0E86\u0E89\u0E8B\u0E8C\u0E8E-\u0E93\u0E98\u0EA0\u0EA4\u0EA6\u0EA8\u0EA9\u0EAC\u0EBA\u0EBE\u0EBF\u0EC5\u0EC7\u0ECE\u0ECF\u0EDA\u0EDB\u0EE0-\u0EFF\u0F48\u0F6D-\u0F70\u0F98\u0FBD\u0FCD\u0FDB-\u0FFF\u10C6\u10C8-\u10CC\u10CE\u10CF\u1249\u124E\u124F\u1257\u1259\u125E\u125F\u1289\u128E\u128F\u12B1\u12B6\u12B7\u12BF\u12C1\u12C6\u12C7\u12D7\u1311\u1316\u1317\u135B\u135C\u137D-\u137F\u139A-\u139F\u13F5-\u13FF\u169D-\u169F\u16F1-\u16FF\u170D\u1715-\u171F\u1737-\u173F\u1754-\u175F\u176D\u1771\u1774-\u177F\u17DE\u17DF\u17EA-\u17EF\u17FA-\u17FF\u180F\u181A-\u181F\u1878-\u187F\u18AB-\u18AF\u18F6-\u18FF\u191D-\u191F\u192C-\u192F\u193C-\u193F\u1941-\u1943\u196E\u196F\u1975-\u197F\u19AC-\u19AF\u19CA-\u19CF\u19DB-\u19DD\u1A1C\u1A1D\u1A5F\u1A7D\u1A7E\u1A8A-\u1A8F\u1A9A-\u1A9F\u1AAE-\u1AFF\u1B4C-\u1B4F\u1B7D-\u1B7F\u1BF4-\u1BFB\u1C38-\u1C3A\u1C4A-\u1C4C\u1C80-\u1CBF\u1CC8-\u1CCF\u1CF7-\u1CFF\u1DE7-\u1DFB\u1F16\u1F17\u1F1E\u1F1F\u1F46\u1F47\u1F4E\u1F4F\u1F58\u1F5A\u1F5C\u1F5E\u1F7E\u1F7F\u1FB5\u1FC5\u1FD4\u1FD5\u1FDC\u1FF0\u1FF1\u1FF5\u1FFF\u200B-\u200F\u202A-\u202E\u2060-\u206F\u2072\u2073\u208F\u209D-\u209F\u20BB-\u20CF\u20F1-\u20FF\u218A-\u218F\u23F4-\u23FF\u2427-\u243F\u244B-\u245F\u2700\u2B4D-\u2B4F\u2B5A-\u2BFF\u2C2F\u2C5F\u2CF4-\u2CF8\u2D26\u2D28-\u2D2C\u2D2E\u2D2F\u2D68-\u2D6E\u2D71-\u2D7E\u2D97-\u2D9F\u2DA7\u2DAF\u2DB7\u2DBF\u2DC7\u2DCF\u2DD7\u2DDF\u2E3C-\u2E7F\u2E9A\u2EF4-\u2EFF\u2FD6-\u2FEF\u2FFC-\u2FFF\u3040\u3097\u3098\u3100-\u3104\u312E-\u3130\u318F\u31BB-\u31BF\u31E4-\u31EF\u321F\u32FF\u4DB6-\u4DBF\u9FCD-\u9FFF\uA48D-\uA48F\uA4C7-\uA4CF\uA62C-\uA63F\uA698-\uA69E\uA6F8-\uA6FF\uA78F\uA794-\uA79F\uA7AB-\uA7F7\uA82C-\uA82F\uA83A-\uA83F\uA878-\uA87F\uA8C5-\uA8CD\uA8DA-\uA8DF\uA8FC-\uA8FF\uA954-\uA95E\uA97D-\uA97F\uA9CE\uA9DA-\uA9DD\uA9E0-\uA9FF\uAA37-\uAA3F\uAA4E\uAA4F\uAA5A\uAA5B\uAA7C-\uAA7F\uAAC3-\uAADA\uAAF7-\uAB00\uAB07\uAB08\uAB0F\uAB10\uAB17-\uAB1F\uAB27\uAB2F-\uABBF\uABEE\uABEF\uABFA-\uABFF\uD7A4-\uD7AF\uD7C7-\uD7CA\uD7FC-\uF8FF\uFA6E\uFA6F\uFADA-\uFAFF\uFB07-\uFB12\uFB18-\uFB1C\uFB37\uFB3D\uFB3F\uFB42\uFB45\uFBC2-\uFBD2\uFD40-\uFD4F\uFD90\uFD91\uFDC8-\uFDEF\uFDFE\uFDFF\uFE1A-\uFE1F\uFE27-\uFE2F\uFE53\uFE67\uFE6C-\uFE6F\uFE75\uFEFD-\uFF00\uFFBF-\uFFC1\uFFC8\uFFC9\uFFD0\uFFD1\uFFD8\uFFD9\uFFDD-\uFFDF\uFFE7\uFFEF-\uFFFB\uFFFE\uFFFF]/g;

FastaDBH.prototype.get_alphabet = function() {
  return this.alphabet;
};

FastaDBH.prototype.clear_indicators = function() {
  "use strict";
  this.popup.innerHTML = "";
  this.indicator.style.width = "0%";
  substitute_classes(this.container, ["good", "error", "warning"], []);
};

FastaDBH.prototype.configure = function (options) {
  "use strict";
  var alphabets;
  if (typeof options === "undefined") {
    options = {};
  }
  alphabets = options["alphabets"];
  if (alphabets != null) {
    if (alphabets["DNA"] && alphabets["PROTEIN"]) {
      this.expect_dna = false;
      this.expect_protein = false;
    } else if (alphabets["DNA"]) {
      this.expect_dna = true;
    } else if (alphabets["PROTEIN"]) {
      this.expect_protein = true;
    }
  }
  this.allow_lc = (options["allow_lc"] == true);
  this.allow_mask = (options["allow_mask"] == true);
  this.allow_ambig = (options["allow_ambigs"] == true);
  this.allow_gap = (options["allow_gaps"] == true);
  this.max_file_size = (typeof options["max_file_size"] == "number" ? options["max_file_size"] : null);
  this.max_name_len = (typeof options["max_name_len"] == "number" ? options["max_name_len"] : null);
  this.max_desc_len = (typeof options["max_desc_len"] == "number" ? options["max_desc_len"] : null);
  this.min_seq_len = (typeof options["min_seq_len"] == "number" ? options["min_seq_len"] : 8);
  this.max_seq_len = (typeof options["max_seq_len"] == "number" ? options["max_seq_len"] : null);
};

FastaDBH.prototype._reset = function () {
  "use strict";
  this.clear_indicators();
  this.update_timer = null;

  this.frac_processed = 0;
  this.alphabet = FastaChecker.ALPH_UNKNOWN;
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

  this.data_non_alpha_count = 0;
  this.data_non_alpha_letters = {};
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
  var fasta_analysis, alphabet_name, letters, letter, lcount;
  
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
  case FastaChecker.UTF_16_LE:// fall through
  case FastaChecker.UTF_16_BE:// fall through
  case FastaChecker.UTF_32_LE: // fall through
  case FastaChecker.UTF_32_BE:
    this._add_msg_row(table, true, "Bad encoding \"" + FastaChecker.ENCODINGS[this.file_type] + "\"" + help);
    fasta_analysis = true;
    break;
  case FastaChecker.RICH_TEXT:
    this._add_msg_row(table, true, "Bad format \"Rich Text\"" + help);
    break;
  case FastaChecker.MS_WORD_DOC:
    this._add_msg_row(table, true, "Bad format \"Microsoft Word Document\"" + help);
    break;
  case FastaChecker.MS_OOXML:
    this._add_msg_row(table, true, "Bad format \"Microsoft Office Document\"" + help);
    break;
  case FastaChecker.UTF_8: // fall through
  default: 
    sum_enc_nul = this.enc_nul[0] + this.enc_nul[1] + this.enc_nul[2] + this.enc_nul[3];
    // first try to determin the encoding by the layout of null bytes
    enc_type = 0;
    if (sum_enc_nul > 10) {
      // cutoff to eliminate most false positives
      if (this.enc_nul[0] == 0 && this.enc_nul[1] > 0 && this.enc_nul[2] > 0 && this.enc_nul[3] > 0) {
        enc_type = FastaChecker.UTF_32_LE;
      } else if (this.enc_nul[0] > 0 && this.enc_nul[1] > 0 && this.enc_nul[2] > 0 && this.enc_nul[3] == 0) {
        enc_type = FastaChecker.UTF_32_BE;
      } else if (this.enc_nul[0] == 0 && this.enc_nul[1] > 0 && this.enc_nul[2] == 0 && this.enc_nul[3] > 0) {
        enc_type = FastaChecker.UTF_16_LE;
      } else if (this.enc_nul[0] > 0 && this.enc_nul[1] == 0 && this.enc_nul[2] > 0 && this.enc_nul[3] == 0) {
        enc_type = FastaChecker.UTF_16_BE;
      }
    }
    if (enc_type !== 0) {
      // we guessed this encoding from the null byte layout
      this._add_msg_row(table, true, "Bad encoding \"" + FastaChecker.ENCODINGS[enc_type] + "\"" + help);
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
    } else if (this.file_type == FastaChecker.UTF_8) {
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
        case FastaChecker.ALPH_UNKNOWN:
          break;
        case FastaChecker.ALPH_DNA:
          if (this.expect_protein) {
            this._add_msg_row(table, false, "Sequences look like DNA but protein was expected.");
          }
          break;
        case FastaChecker.ALPH_PROTEIN:
          if (this.expect_dna) {
            this._add_msg_row(table, false, "Sequences look like protein but DNA was expected.");
          }
          break;
        default:
          throw new Error("Illegal Value!");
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
          "Found a sequence shorter than the minimum allowed length of " +
          this.min_seq_len + " on line LINES",
          "Found COUNT sequences shorter than the minimum allowed length of " + 
          this.min_seq_len + " on lines LINES");
        reasons.push(reason);
      }
      if (this.long_seqs.length > 0) {
        reason = this._lines_to_str(this.long_seqs, 10,
          "Found a sequence longer than the maximum allowed length of " +
          this.max_seq_len + " on line LINES",
          "Found COUNT sequences longer than the maximum allowed length of " +
          this.max_seq_len + " on lines LINES");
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
      if (this.data_non_alpha_count > 0) {
        letters = "";
        lcount = 0;
        for (letter in this.data_non_alpha_letters) {
          if (!this.data_non_alpha_letters.hasOwnProperty(letter)) continue;
          if (FastaDBH.control_char_re.test(letter)) continue;
          if (++lcount > 5) break;
          else if (lcount == 5) letters += " and ";
          else if (lcount > 0) letters += ", ";
          letters += "'" + letter + "'";
        }
        if (letters.length > 0) {
          
        }
        if (this.data_non_alpha_count == 1) {
          reason = "Found a character " + (letters.length > 0 ? letters + " " : "") +
            "not in the " + alphabet_name + " on ";
        } else {
          reason = "Found " + this.data_non_alpha_count + " characters " + 
            (letters.length > 0 ? "(including " + letters + ") " : "") + 
            "not in the " + alphabet_name + " on ";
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

FastaDBH.prototype.begin = function (file_size) {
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
  if (this.max_file_size != null && file_size > this.max_file_size) {
    this._warn();
    this.warned_file_size = file_size;
    this.update_needed = true;
  }
};

FastaDBH.prototype.end = function (alphabet) {
  "use strict";
  if (this.update_timer) {
    clearInterval(this.update_timer);
    this.update_timer = null;
  }
  this.alphabet = alphabet;
  if (this.expect_dna && alphabet == FastaChecker.ALPH_PROTEIN) {
    this._warn();
  } else if (this.expect_protein && alphabet == FastaChecker.ALPH_DNA) {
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
    case FastaChecker.ENCODE_MISSING:
      this.enc_missing++;
      break;
    case FastaChecker.ENCODE_NOT_COMPACT:
      this.enc_not_compact++;
      break;
    case FastaChecker.ENCODE_ILLEGAL:
      this.enc_illegal++;
      break;
    case FastaChecker.ENCODE_NUL:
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

FastaDBH.prototype.missing_seq_name = function (byte_offset, line) {
  "use strict";
  this._error();
  this.miss_ids.push(line);
  this.update_needed = true;
};

FastaDBH.prototype.seq_name = function (byte_offset, line, seq_name) {
  "use strict";
  if (this.max_name_len != null && seq_name.length > this.max_name_len) {
    this._warn();
    this.id_lines.push(line);
  }
};

FastaDBH.prototype.dup_seq_name = function (byte_offset, line,
    seq_name, dup_byte_offset, dup_line) {
  "use strict";
  this._error();
  this.dup_ids.push(line);
  this.update_needed = true;
};

FastaDBH.prototype.desc_len = function (byte_offset, line, seq_name, desc_len) {
  "use strict";
  if (this.max_desc_len != null && desc_len > this.max_desc_len) {
    this._warn();
    this.desc_lines.push(line);
  }
};

FastaDBH.prototype.bad_seq_data = function (byte_offset, line,
    column, seq_line, seq_name, seq_offset, type, character) {
  "use strict";
  var lines;
  this._error();
  this.data_err++;
  if ((type & FastaChecker.FASTA_ALPHA) !== 0) {
    if (!this.allow_gap && (type & FastaChecker.FASTA_GAP) != 0) {
      this.data_gap_count++;
      this.data_gap_letters[character] = true;
      lines = this.data_gap_lines;
    } else if (!this.allow_ambig && (type & FastaChecker.FASTA_AMBIG) != 0) {
      this.data_ambig_count++;
      this.data_ambig_letters[character] = true;
      lines = this.data_ambig_lines;
    } else if (!this.allow_mask && (type & FastaChecker.FASTA_MASK) != 0) {
      this.data_mask_count++;
      this.data_mask_letters[character] = true;
      lines = this.data_mask_lines;
    } else if (!this.allow_lc && (type & FastaChecker.FASTA_LC) != 0) {
      this.data_lc_count++;
      this.data_lc_letters[character] = true;
      lines = this.data_lc_lines;
    } else {
      throw new Error("Should not get here");
    }
  } else {
    lines = this.data_non_alpha_lines;
    this.data_non_alpha_count++;
    this.data_non_alpha_letters[character] = true;
  }
  if (lines.length === 0 || lines[lines.length-1] < line) {
    lines.push(line);
  }
  if (this.data_seq_line != seq_line) {
    this.data_err_seq++;
    this.data_seq_line = seq_line;
  }
};

FastaDBH.prototype.seq_len = function (byte_offset, line, seq_name, seq_length) {
  "use strict";
  if (this.max_seq_len != null && seq_length > this.max_seq_len) {
    this.long_seqs.push(line);
  } else if (this.min_seq_len != null && seq_length < this.min_seq_len) {
    this.short_seqs.push(line);
  } else {
    return;
  }
  this._error();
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

FastaDBH.prototype.warn_chevron = function (byte_offset, line,
    column) {
  "use strict";
  this._warn();
  if (this.chev_lines.length === 0 || this.chev_lines[this.chev_lines.length-1] < line) {
    this.chev_lines.push(line);
  }
  this.update_needed = true;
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

var SequenceInput = function(container, options) {
  "use strict";
  var me;
  // make 'this' accessable in inner scopes
  me = this;
  // default fasta options
  // store the parameters
  this.container = container;
  this.options = options;
  // lookup relevent components
  this.source = this.container.querySelector("select.sequence_source");
  // get the text related parts
  this.text_surround = this.container.querySelector("div.sequence_text");
  this.text_indicator = this.text_surround.querySelector("span.indicator");
  this.text_control = this.text_surround.querySelector(".editor");
  this.text_area = this.text_control.querySelector("textarea");
  this.text_backdrop = this.text_control.querySelector("span");
  this.text_popup = this.text_surround.querySelector("div.popup");
  this.text_dbh = new FastaDBH(this.text_surround, this.text_indicator, this.text_popup, options);
  // get the file related parts
  this.file_surround = this.container.querySelector("span.sequence_file");
  this.file_indicator = this.file_surround.querySelector("span.indicator");
  this.file_input = this.file_surround.querySelector("input");
  this.file_popup = this.file_surround.querySelector("div.popup");
  this.file_dbh = new FastaDBH(this.file_surround, this.file_indicator, this.file_popup, options);
  // get the database related parts
  this.db_listing = container.querySelector("select.sequence_db.listing");
  this.db_version = container.querySelector("select.sequence_db.version");
  // get the embed related parts
  this.embed_surround = this.container.querySelector("span.sequence_embed");
  this.embed_hin = (this.embed_surround != null ? this.embed_surround.querySelector("input.data") : null);
  // other things
  this.parser = null;
  this.timer = null;
  // initialise
  this._source_update();
  this._text_update();
  this._file_update();
  // add listeners
  this.source.addEventListener('change', function() {
    me._source_update();
  }, false);
  // detect typing or pasting into motif text area
  this.text_area.addEventListener('input', function() {
    me._text_update(); 
  }, false);
  // detect file changes
  this.file_input.addEventListener('change', function() {
    me._file_update();
  }, false);
  // detect db changes
  if (this.db_listing != null) {
    this.db_listing.addEventListener('change', function() {
      me._load_versions(+me.db_listing.value);
    }, false);
  }
  if (this.db_version != null) {
    this.db_version.addEventListener('change', function() {
      //TODO get the alphabets available for this version
    },false);
  }
};

SequenceInput.prototype.get_alphabet = function() {
  "use strict";
  var source, id;
  source = this.source.value;
  if (/^\d+$/.test(source)) {
    id = parseInt(source, 10);
    source = "db";
  }
  if (source == "text") {
    
  } else if (source == "file") {

  } else if (source == "db") {

  } else if (source == "embed") {

  }
};

SequenceInput.prototype._source_update = function() {
  "use strict";
  var source, id;
  source = this.source.value;
  if (/^\d+$/.test(source)) {
    id = parseInt(source, 10);
    source = "db";
  }
  substitute_classes(this.container, ["text", "file", "embed", "db"], [source]);
  if (this.parser) this.parser.cancel();
  if (source == "text") {
    this._text_validate();
  } else if (source == "file") {
    this._file_validate();
  } else if (source == "db") {
    this._load_listings(id);
  }
};

SequenceInput.prototype._text_validate = function() {
  var file;
  if (this.parser) this.parser.cancel();
  if (this.text_area.value.length == 0) {
    this.text_dbh.clear_indicators();
    return;
  }
  file = new Blob([this.text_area.value], {"type": "text\/plain"});
  this.text_dbh.configure(this.options);
  this.parser = new FastaChecker(this.text_dbh);
  this.parser.process_blob(file);
};

SequenceInput.prototype._text_update = function() {
  "use strict";
  var nodes, me;
  nodes = document.createTextNode(this.text_area.value);
  if (this.text_backdrop.firstChild) {
    this.text_backdrop.replaceChild(nodes, this.text_backdrop.firstChild);
  } else {
    this.text_backdrop.appendChild(nodes);
  }
  if (this.source.value == "text") {
    if (this.timer) window.clearTimeout(this.timer);
    me = this;
    this.timer = window.setTimeout(function() {
      me.timer = null;
      me._text_validate();
    }, 300);
  }
};

SequenceInput.prototype._file_validate = function() {
  var file;
  if (this.parser) this.parser.cancel();
  if (!(file = this.file_input.files[0])) {
    this.file_dbh.clear_indicators();
    return;
  }
  this.file_dbh.configure(this.options);
  this.parser = new FastaChecker(this.file_dbh);
  this.parser.process_blob(file);
};

SequenceInput.prototype._file_update = function() {
  "use strict";
  if (this.source.value == "file") {
    this._file_validate();
  }
};

SequenceInput.prototype._load_listings = function(category_id) {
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
      self._load_versions(parseInt(list.value, 10));
    }
  }, false);
  request.open("GET", url, true);
  request.send();
};

SequenceInput.prototype._load_versions = function(listing_id) {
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
