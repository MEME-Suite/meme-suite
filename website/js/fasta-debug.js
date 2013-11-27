

var FastaChecker = function (handler, options) {
  "use strict";
  // store a reference to the handler
  this.handler = handler;
  // check options
  if (typeof options === "undefined") options = {};
  // remember the names of the sequences that we've seen to ensure none are duplicated
  this.allow_duplicates = false;
  // these options are not as useful as I thought because frequently you are trying
  // to guess the alphabet and don't know it in advance
  this.expect_dna = (typeof this.handler.expect_dna == "boolean" ? this.handler.expect_dna : false);
  this.expect_protein = (typeof this.handler.expect_protein == "boolean" ? this.handler.expect_protein : false);
  if (this.expect_dna && this.expect_protein) throw new Error(
      "Alphabet can not be restricted to DNA and protein simultaniously!");
  // allow sequence characters which are a wildcard and are commonly used for masking
  this.allow_sequence_masking = true;
  // allow ambiguous sequence characters
  this.allow_ambigs = true;
  if (this.allow_ambigs) this.allow_sequence_masking = true;
  // allow characters which indicate a gap inserted for the purpose of alignment
  this.allow_gaps = false;
  // only allow the sequence to be represented with uppercase letters
  this.only_uppercase = false;
  // enable the MEME extension "WEIGHTS"
  this.allow_weights = (typeof this.handler.allow_weights == "boolean" ? this.handler.allow_weights : false);
  // setup a charCode mapping for the allowed characters in the sequence
  this.alpha_map = FastaChecker.make_alpha_map(this.expect_dna, this.expect_protein);
  // allow_sequence_masking the allowed bit-set for alphabet characters
  this.alpha_bitmask = (this.allow_sequence_masking ? 0 : FastaChecker.FASTA_MASK) |
      (this.allow_ambigs ? 0 : FastaChecker.FASTA_AMBIG) | 
      (this.allow_gaps ? 0 : FastaChecker.FASTA_GAP) | 
      (this.only_uppercase ? FastaChecker.FASTA_LC : 0);
  this.letter_map = FastaChecker.make_letter_map();
  this.letter_counts = [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0];
  // other
  this.byte_offset = 0;
  this.line = 0;
  this.column = 0;
  // vars for reading UTF-8
  this.code_len = 0; // length of code-point
  this.code_read = 0; // bytes read of code-point
  this.code_data = 0; // bits of code-point, will be code-point when fully read
  this.code_min = 0; // minimum value allowed for code-point based on length
  // single character buffer
  this.prev_data = 0x0; // char code of previous character
  this.prev_type = FastaChecker.FASTA_UNDEFINED; // type of previous character
  // current parsing function
  this.process = this._process_start;
  // other stuff
  this.seq_count = 0;
  this.seen_seqs = {};
  this.seq_byte_offset = 0;
  this.seq_line = 0;
  this.seq_name = "";
  this.seq_desc_len = 0;
  this.seq_offset = 0;
  this.sequences = 0;
  this.after_comment = null;
  this.weight = "";
  this.weight_byte_offset = 0;
  this.weight_column = 0;
  // abort flag
  this.give_up = false;
};

//******************************************************************************
// Static variables used by the FastaChecker object
//******************************************************************************
FastaChecker.FASTA_UNDEFINED = 0; // Undefined or unset
FastaChecker.FASTA_NON_ALPHA = 1; // A character not in the alphabet and not whitespace
FastaChecker.FASTA_ALPHA = 2; // A character that is in the current alphabet
FastaChecker.FASTA_NUL = 3; // A character that should never appear (eg NUL)
// the following 4 can be combined (OR-ed) with FASTA_ALPHA
FastaChecker.FASTA_LC = 4; // In the alphabet but lowercase
FastaChecker.FASTA_MASK = 8; // Ambiguous catch all character, used for masking.
FastaChecker.FASTA_AMBIG = 16; // In the alphabet but ambiguous
FastaChecker.FASTA_GAP = 32; // In the alphabet but gap, not valid with UC or AMBIG
// other characters
FastaChecker.FASTA_CHEVRON = 64; // NB a cheveron ('>') is also a FASTA_NON_ALPHA
FastaChecker.FASTA_COMMENT = 128; // NB a comment (';') is also a FASTA_NON_ALPHA
FastaChecker.FASTA_WHITESPACE = 256;
FastaChecker.FASTA_NEWLINE = 512;
// As newlines can be made up of pairs of characters eg \r\n, this flag can be
// OR-ed with FASTA_NEWLINE to indicate which is the first in a pair
FastaChecker.FASTA_BEGIN_NL = 1024; 

// constants representing encoding errors
FastaChecker.ENCODE_MISSING = 1; // missing an expected continuation character
FastaChecker.ENCODE_NOT_COMPACT = 2; // code point uses more bytes than required
FastaChecker.ENCODE_ILLEGAL = 3; // a byte of FE or FF
FastaChecker.ENCODE_NUL = 4; // a NUL strongly suggests that it's not UTF-8

// file formats/encodings
FastaChecker.UTF_8 = 1;
FastaChecker.UTF_16_BE = 2;
FastaChecker.UTF_16_LE = 3;
FastaChecker.UTF_32_BE = 4;
FastaChecker.UTF_32_LE = 5;
FastaChecker.RICH_TEXT = 6;
FastaChecker.MS_WORD_DOC = 7;
FastaChecker.MS_OOXML = 8;
FastaChecker.ENCODINGS = ["Undefined", "UTF-8", "UTF-16 (big endian)", 
  "UTF-16 (little endian)", "UTF-32 (big endian)", "UTF-32 (little endian)",
  "Rich Text", "Microsoft Word Document", "Microsoft Office File"];

// Alphabets
FastaChecker.ALPH_UNKNOWN = 0;
FastaChecker.ALPH_DNA = 1;
FastaChecker.ALPH_PROTEIN = 2;

//******************************************************************************
// Static functions used by the FastaChecker object
//******************************************************************************
FastaChecker.add_to_letter_map = function (map, letters, flags) {
  "use strict";
  var i, lc_letters;
  lc_letters = letters.toLowerCase();
  for (i = 0; i < letters.length; i++) {
    map[letters.charCodeAt(i)] = flags;
    if (letters[i] != lc_letters[i]) {
      map[lc_letters.charCodeAt(i)] = flags | FastaChecker.FASTA_LC;
    }
  }
};

FastaChecker.make_alpha_map = function (only_allow_dna, only_allow_protein) {
  "use strict";
  var i, alpha_map;
  alpha_map = new Int16Array(128);
  for (i = 0; i < alpha_map.length; i++) alpha_map[i] = FastaChecker.FASTA_NON_ALPHA;
  // mark some characters as illegal
  alpha_map[0x0] = FastaChecker.FASTA_NUL; // NUL should not appear in UTF-8 FASTA files
  if (only_allow_dna) {
    // allow U for RNA as that's how the MEME Suite does it.
    FastaChecker.add_to_letter_map(alpha_map, "ACGTU", FastaChecker.FASTA_ALPHA);
    FastaChecker.add_to_letter_map(alpha_map, "N", FastaChecker.FASTA_ALPHA | FastaChecker.FASTA_MASK);
    FastaChecker.add_to_letter_map(alpha_map, "RYKMSWBDHV", FastaChecker.FASTA_ALPHA | FastaChecker.FASTA_AMBIG);
  } else if (only_allow_protein) {
    //technically O and U are also in the protein alphabet, 
    //but they are unsupported by the MEME Suite.
    FastaChecker.add_to_letter_map(alpha_map, "ACDEFGHIKLMNPQRSTVWY", FastaChecker.FASTA_ALPHA);
    FastaChecker.add_to_letter_map(alpha_map, "X", FastaChecker.FASTA_ALPHA | FastaChecker.FASTA_MASK);
    FastaChecker.add_to_letter_map(alpha_map, "BZ", FastaChecker.FASTA_ALPHA | FastaChecker.FASTA_AMBIG);
  } else {
    // J is the only character not in the combined DNA + protein
    // the proteins O and U are not supported by the MEME Suite
    // but U stays because it's in RNA
    FastaChecker.add_to_letter_map(alpha_map, "ABCDEFGHIKLMNPQRSTUVWXYZ", FastaChecker.FASTA_ALPHA);
  }
  FastaChecker.add_to_letter_map(alpha_map, ".-", FastaChecker.FASTA_ALPHA | FastaChecker.FASTA_GAP);
  FastaChecker.add_to_letter_map(alpha_map, " \t\f", FastaChecker.FASTA_WHITESPACE);
  FastaChecker.add_to_letter_map(alpha_map, "\n\r", FastaChecker.FASTA_NEWLINE);
  alpha_map[">".charCodeAt(0)] = FastaChecker.FASTA_CHEVRON | FastaChecker.FASTA_NON_ALPHA;
  alpha_map[";".charCodeAt(0)] = FastaChecker.FASTA_COMMENT | FastaChecker.FASTA_NON_ALPHA;
  return alpha_map;
};

FastaChecker.make_letter_map = function () {
  "use strict";
  var i, start_lc, start_uc, index_map;
  index_map = new Int8Array(128);
  for (i = 0; i < index_map.length; i++) index_map[i] = 0;
  start_lc = "a".charCodeAt(0);
  start_uc = "A".charCodeAt(0);
  for (i = 0; i < 26; i++) {
    index_map[i + start_lc] = i+1;
    index_map[i + start_uc] = i+1;
  }
  return index_map;
}

FastaChecker.check_magic = function (chunk, magic_no) {
  "use strict";
  var i;
  if (chunk.length >= magic_no.length) {
    for (i = 0; i < magic_no.length; i++) {
      if (chunk[i] !== magic_no[i]) {
        return false;
      }
    }
    return true;
  }
  return false;
};

//******************************************************************************
// Private functions
//******************************************************************************

//
// Check for duplicate sequence names
//
FastaChecker.prototype._check_seq_name = function () {
  "use strict";
  var seqs_with_name, pos, dup_pos;
  if (this.seq_name.length === 0) {
    if (typeof this.handler.missing_seq_name == "function") {
      this.handler.missing_seq_name(this.seq_byte_offset, this.seq_line);
    }
  } else {
    if (typeof this.handler.seq_name == "function") {
      this.handler.seq_name(this.seq_byte_offset, this.seq_line, this.seq_name);
    }
    if (!this.allow_duplicates) {
      pos = {"byte_offset": this.seq_byte_offset, "line": this.seq_line};
      // check the name is unique
      seqs_with_name = this.seen_seqs[this.seq_name];
      if (typeof seqs_with_name !== "undefined") {
        dup_pos = seqs_with_name[0];
        if (typeof this.handler.dup_seq_name == "function") {
          this.handler.dup_seq_name(pos.byte_offset, pos.line, this.seq_name, 
              dup_pos.byte_offset, dup_pos.line);
        }
        seqs_with_name.push(pos);
      } else {
        this.seen_seqs[this.seq_name] = [pos];
      }
    } 
  }
};

// 
// Checks that the length of the last read sequence is at least equal to the
// minimum length and at most equal to the maximum length
//
FastaChecker.prototype._check_seq_len = function () {
  "use strict";
  if (typeof this.handler.seq_len == "function") {
    this.handler.seq_len(this.seq_byte_offset, this.seq_line, this.seq_name, this.seq_offset);
  }
  this.seq_count++;
};

//
// Test for Unicode BOM U+FEFF in various encodings. We only accept UTF-8
// without BOM but it seems polite to tell the user that they have the wrong
// format if possible.
//
FastaChecker.prototype._process_magic_number = function (chunk) {
  "use strict";
  if (chunk.length >= 2) {
    if (chunk[0] == 0xFE && chunk[1] == 0xFF) { 
      //UTF-16 big endian BOM
      if (typeof this.handler.magic_no == "function") this.handler.magic_no(FastaChecker.UTF_16_BE);
      return 2;
    } else if (chunk[0] == 0xFF && chunk[1] == 0xFE && 
        (chunk.length < 4 || chunk[2] != 0x0 || chunk[3] != 0x0)) {
      //UTF-16 little endian BOM
      if (typeof this.handler.magic_no == "function") this.handler.magic_no(FastaChecker.UTF_16_LE);
      return 2;
    }
  }
  if (FastaChecker.check_magic(chunk, [0xEF, 0xBB, 0xBF])) {
    // evil!! UTF-8 BOM
    if (typeof this.handler.magic_no == "function") this.handler.magic_no(FastaChecker.UTF_8);
    return 3;
  }
  if (FastaChecker.check_magic(chunk, [0xFF, 0xFE, 0x0, 0x0])) {
    // UTF-32 little endian BOM
    if (typeof this.handler.magic_no == "function") this.handler.magic_no(FastaChecker.UTF_32_LE);
    return 4;
  }
  if (FastaChecker.check_magic(chunk, [0x0, 0x0, 0xFE, 0xFF])) {
    // UTF-32 big endian BOM
    if (typeof this.handler.magic_no == "function") this.handler.magic_no(FastaChecker.UTF_32_BE);
    return 4;
  }
  // test for rich text format
  if (FastaChecker.check_magic(chunk, [0x7B, 0x5C, 0x72, 0x74, 0x66, 0x31])) {
    if (typeof this.handler.magic_no == "function") this.handler.magic_no(FastaChecker.RICH_TEXT);
    throw "BadEncodingException";
  }
  // test for old MS Office, hoping to catch doc files here
  if (FastaChecker.check_magic(chunk, [0xD0, 0xCF, 0x11, 0xE0, 0xA1, 0xB1, 0x1A, 0xE1])) {
    // test for word document sub heading
    if (chunk.length > 516 && FastaChecker.check_magic(chunk.subarray(512, 516), [0xEC, 0xA5, 0xC1, 0x00])) {
      // word document!
      if (typeof this.handler.magic_no == "function") this.handler.magic_no(FastaChecker.MS_WORD_DOC);
      throw "BadEncodingException";
    }
  }
  // test for DOCX, PPTX, XLSX
  if (FastaChecker.check_magic(chunk, [0x50, 0x4B, 0x03, 0x04])) {
    if (typeof this.handler.magic_no == "function") this.handler.magic_no(FastaChecker.MS_OOXML);
    throw "BadEncodingException";
  }
  // no magic number found, this is good news
  return 0;
};

FastaChecker.prototype._process_start = function (char_code, char_type) {
  "use strict";
  if (this.column === 0 && ((char_type & FastaChecker.FASTA_CHEVRON) != 0)) {
    this.process = this._process_name;
    this.seq_name = "";
    this.seq_offset = 0;
    this.seq_byte_offset = this.byte_offset;
    this.seq_line = this.line;
  } else if (this.column === 0 && ((char_type & FastaChecker.FASTA_COMMENT) != 0)) {
    this.after_comment = this._process_start;
    this.process = this._process_comment;
    if (typeof this.handler.comment == "function") {
      this.handler.comment(this.byte_offset, this.line);
    }
  } else if ((char_type & (FastaChecker.FASTA_ALPHA | FastaChecker.FASTA_NON_ALPHA)) != 0) {
    if ((char_type & FastaChecker.FASTA_CHEVRON) != 0) {
      // possible misplaced sequence start
      if (typeof this.handler.warn_chevron == "function") {
        this.handler.warn_chevron(this.byte_offset, this.line, this.column);
      }
    }
    if (typeof this.handler.bad_pre_seqs == "function") {
      this.handler.bad_pre_seqs(this.byte_offset, this.line, this.column, 
          char_type, String.fromCharCode(char_code));
    }
  }
};

FastaChecker.prototype._process_comment = function (char_code, char_type) {
  if ((char_type & FastaChecker.FASTA_NEWLINE) != 0) {
    this.process = this.after_comment;
  }
};

FastaChecker.prototype._process_name = function (char_code, char_type) {
  "use strict";
  var allow_weights;
  if ((char_type & (FastaChecker.FASTA_WHITESPACE | FastaChecker.FASTA_NEWLINE)) != 0) {
    // end of the sequence name
    if (this.allow_weights && this.seq_name == "WEIGHTS") {
      if ((char_type & FastaChecker.FASTA_NEWLINE) != 0) {
        this.process = this._process_post_weights;
      } else {
        this.process = this._process_weights;
        this.weight = "";
        this.weight_byte_offset = this.byte_offset + 1;
        this.weight_column = this.column + 1;
      }
      return;
    }
    this._check_seq_name();
    if ((char_type & FastaChecker.FASTA_WHITESPACE) != 0) {
      this.seq_desc_len = 0;
      this.process = this._process_description;
    } else { //newline!
      this.process = this._process_sequence;
    }
  } else {
    if ((char_type & FastaChecker.FASTA_CHEVRON) != 0) {
      // possible misplaced sequence start
      if (typeof this.handler.warn_chevron == "function") {
        this.handler.warn_chevron(this.byte_offset, this.line, this.column);
      }
    }
    this.seq_name += String.fromCharCode(char_code);
  }
};

FastaChecker.prototype._process_description = function (char_code, char_type) {
  "use strict";
  if ((char_type & FastaChecker.FASTA_NEWLINE) != 0) {
    // end of the description
    if (typeof this.handler.desc_len == "function") {
      this.handler.desc_len(this.seq_byte_offset, this.seq_line,
          this.seq_name, this.seq_desc_len);
    }
    this.process = this._process_sequence;
  } else {
    this.seq_desc_len++;
    if ((char_type & FastaChecker.FASTA_CHEVRON) != 0) {
      // possible misplaced sequence start
      if (typeof this.handler.warn_chevron == "function") {
        this.handler.warn_chevron(this.byte_offset, this.line, this.column);
      }
    }
  }
};

FastaChecker.prototype._process_weights = function (char_code, char_type) {
  "use strict";
  if ((char_type & (FastaChecker.FASTA_WHITESPACE | FastaChecker.FASTA_NEWLINE)) != 0) {
    var is_weight = /^(:?[10](?:\.\d*)?)?$/;
    var weight = parseFloat(this.weight);
    if (!is_weight.test(this.weight) || weight > 1 || weight == 0) {
      if (typeof this.handler.bad_weight == "function") {
        this.handler.bad_weight(this.weight_byte_offset, this.line, this.weight_column, this.weight);
      }
    }
    this.weight = "";
    this.weight_byte_offset = this.byte_offst + 1;
    this.weight_column = this.column + 1;
    if ((char_type & FastaChecker.FASTA_NEWLINE) != 0) {
      this.process = this._process_post_weights;
    }
  } else {
    this.weight += String.fromCharCode(char_code);
  }
};

FastaChecker.prototype._process_post_weights = function (char_code, char_type) {
  "use strict";
  if (this.column === 0 && (char_type & FastaChecker.FASTA_CHEVRON) != 0) {
    // new sequence
    this.process = this._process_name;
    this.seq_name = "";
    this.seq_offset = 0;
    this.seq_byte_offset = this.byte_offset;
    this.seq_line = this.line;
  } else if (this.column === 0 && (char_type & FastaChecker.FASTA_COMMENT) != 0) {
    // comment
    this.after_comment = this._process_post_weights;
    this.process = this._process_comment;
    if (typeof this.handler.comment == "function") {
      this.handler.comment(this.byte_offset, this.line);
    }
  } else if ((char_type & (FastaChecker.FASTA_ALPHA | FastaChecker.FASTA_NON_ALPHA)) != 0) {
    // text before sequence
    if ((char_type & FastaChecker.FASTA_CHEVRON) != 0) {
      // possible misplaced sequence start
      if (typeof this.handler.warn_chevron == "function") {
        this.handler.warn_chevron(this.byte_offset, this.line, this.column);
      }
    }
    if (typeof this.handler.bad_post_weights == "function") {
      this.handler.bad_post_weights(this.byte_offset, this.line, this.column, 
          char_type, String.fromCharCode(char_code));
    }
  }
};

//
// This is used when reading sequence data and hence only valid sequence
// data or the start of a new sequence is allowed.
//
FastaChecker.prototype._process_sequence = function (char_code, char_type) {
  "use strict";
  if ((char_type & FastaChecker.FASTA_ALPHA) != 0) { // An alphabet character
    if ((char_type & this.alpha_bitmask) != 0) {
      // though not allowed by current settings
      if (typeof this.handler.bad_seq_data == "function") {
        this.handler.bad_seq_data(this.byte_offset, this.line, this.column, 
            this.seq_line, this.seq_name, this.seq_offset, char_type,
            String.fromCharCode(char_code));
      }
    }
    this.seq_offset++;
    this.letter_counts[this.letter_map[char_code]]++;
  } else if (this.column === 0 && (char_type & FastaChecker.FASTA_CHEVRON) != 0) {
    // new sequence
    this._check_seq_len();
    this.process = this._process_name;
    this.seq_name = "";
    this.seq_offset = 0;
    this.seq_byte_offset = this.byte_offset;
    this.seq_line = this.line;
  } else if (this.column === 0 && (char_type & FastaChecker.FASTA_COMMENT) != 0) {
    // comment
    this.after_comment = this._process_sequence;
    this.process = this._process_comment;
    if (typeof this.handler.comment == "function") {
      this.handler.comment(this.byte_offset, this.line);
    }
  } else if ((char_type & FastaChecker.FASTA_NON_ALPHA) != 0) {
    // non-alpha character, should not be in a sequence!
    if ((char_type & FastaChecker.FASTA_CHEVRON) != 0) {
      // possible misplaced sequence start
      if (typeof this.handler.warn_chevron == "function") {
        this.handler.warn_chevron(this.byte_offset, this.line, this.column);
      }
    }
    if (typeof this.handler.bad_seq_data == "function") {
      this.handler.bad_seq_data(this.byte_offset, this.line, this.column,
          this.seq_line, this.seq_name, this.seq_offset, char_type,
          String.fromCharCode(char_code));
    }
    this.seq_offset++;
    if (char_code < 128) {
      this.letter_counts[this.letter_map[char_code]]++;
    } else {
      this.letter_counts[0]++;
    }
  }
  // white space is ignored...
};

//******************************************************************************
// Public functions
//******************************************************************************

FastaChecker.prototype.process_chunk = function (chunk) {
  "use strict";
  var i, code_len, code_read, code_data, code_min, code_type;
  // load state
  code_len = this.code_len;
  code_read = this.code_read;
  code_data = this.code_data;
  code_min = this.code_min;
  // check the first chunk for byte order marks or other file format indicators
  i = 0;
  if (this.byte_offset === 0) {
    i = this._process_magic_number(chunk);
  }
  for (; i < chunk.length; i++) {
    if (code_len > 0) { // continuation of UTF-8 character
      code_read++;
      // expect continuation of a UTF-8 character = 10xxxxxx
      if ((chunk[i] & 0xC0) != 0x80) {
        // bad UTF-8 character, should do some kind of recovery?
        if (typeof this.handler.invalid_encoding == "function") {
          this.handler.invalid_encoding(this.byte_offset, FastaChecker.ENCODE_MISSING);
        }
        // increment the byte offset past the character
        this.byte_offset += code_read;
        // reset for the next character
        code_len = 0;
        continue;
      }
      code_data = code_data << 6;
      code_data |= (0x3F & chunk[i]);
      if (code_len == code_read) {
        // done, process
        // check that minimal bytes were used
        if (code_data < code_min) {
          // bad UTF-8 character
          if (typeof this.handler.invalid_encoding == "function") {
            this.handler.invalid_encoding(this.byte_offset, FastaChecker.ENCODE_NOT_COMPACT);
          }
        } else {
          // complete and valid UTF-8 character
          if ((this.prev_type & FastaChecker.FASTA_NEWLINE) != 0) {
            this.line++;
            this.column = 0;
          }
          console.log("" + code_data + " : " + String.fromCharCode(code_data))
          this.process(code_data, FastaChecker.FASTA_NON_ALPHA);
          this.prev_data = code_data;
          this.prev_type = FastaChecker.FASTA_NON_ALPHA;
          this.column++;
        }
        // increment the byte offset past the character
        this.byte_offset += code_len;
        // reset for the next character
        code_len = 0;
      }
    } else if ((chunk[i] & 0x80) != 0) { // outside of ASCII range
      code_read = 1;
      if ((chunk[i] & 0xE0) == 0xC0) { // 110xxxxx = 2 bytes
        code_len = 2;
        code_data = chunk[i] & 0x1F;
        code_min = 0x7F; // must need more than 7 bits
      } else if ((chunk[i] & 0xF0) == 0xE0) { // 1110xxxx = 3 bytes
        code_len = 3;
        code_data = chunk[i] & 0x0F;
        code_min = 0x7FF; // must need more than 11 bits
      } else if ((chunk[i] & 0xF8) == 0xF0) { // 11110xxx = 4 bytes
        code_len = 4;
        code_data = chunk[i] & 0x07;
        code_min = 0xFFFF; // must need more than 16 bits
      } else if ((chunk[i] & 0xFC) == 0xF8) { // 111110xx = 5 bytes
        code_len = 5;
        code_data = chunk[i] & 0x03;
        code_min = 0x1FFFFF; // must need more than 21 bits
      } else if ((chunk[i] & 0xFE) == 0xFC) { // 1111110x = 6 bytes
        code_len = 6;
        code_data = chunk[i] & 0x01;
        code_min = 0x3FFFFFF; // must need more than 26 bits
      } else { // 0xFE or 0xFF, both are invalid
        // bad UTF-8 character
        if (typeof this.handler.invalid_encoding == "function") {
          this.handler.invalid_encoding(this.byte_offset, FastaChecker.ENCODE_ILLEGAL);
        }
        // increment the offset
        this.byte_offset++;
        // start over afresh for the next character
        code_len = 0;
      }
    } else { // within ASCII range
      code_data = chunk[i];
      code_type = this.alpha_map[code_data];
      if (code_type == FastaChecker.FASTA_NUL) {
        // Control chars are valid UTF-8 but most should never appear in
        // a FASTA file (especially NUL) which leads me to suspect the file is not in
        // UTF-8 encoding...
        if (typeof this.handler.invalid_encoding == "function") {
          this.handler.invalid_encoding(this.byte_offset, FastaChecker.ENCODE_NUL);
        }
      } else {
        // see if the previous was a newline
        if ((this.prev_type & FastaChecker.FASTA_NEWLINE) != 0) {
          // see what the current char is
          if ((code_type & FastaChecker.FASTA_NEWLINE) == 0) {
            // not a newline, so line is incremented by previous newline
            this.line++;
            this.column = 0;
          } else {
            // current char is a newline, so line is only incremented if 
            // the previous is identical char or it is not a newline beginning
            if (this.prev_data == code_data || ((this.prev_type & FastaChecker.FASTA_BEGIN_NL) == 0)) {
              this.line++;
              this.column = 0;
              // so by deduction the current char is a newline beginning
              code_type |= FastaChecker.FASTA_BEGIN_NL;
            }
          }
        } else {
          // previous char is not a newline
          if ((code_type & FastaChecker.FASTA_NEWLINE) != 0) {
            // so by deduction the current char is a newline beginning
            code_type |= FastaChecker.FASTA_BEGIN_NL;
          }
        }
        this.process(code_data, code_type);
        this.prev_data = code_data;
        this.prev_type = code_type;
        this.column++;
      }
      this.byte_offset++;
    }
  }
  // record state
  this.code_len = code_len;
  if (code_len > 0) {
    this.code_read = code_read;
    this.code_data = code_data;
    this.code_min = code_min;
  } else {
    this.code_read = 0;
    this.code_data = 0;
    this.code_min = 0;
  }
};

FastaChecker.prototype.process_end = function () {
  "use strict";
  if (this.process === this._process_comment) {
    this.process = this.after_comment;
  }
  if (this.process === this._process_start) {
    if (typeof this.handler.seq_count == "function") {
      this.handler.seq_count(this.seq_count);
    }
    return;
  }
  if (this.process === this._process_name) {
    this._check_seq_name();
  }
  this._check_seq_len();
  if (typeof this.handler.seq_count == "function") {
    this.handler.seq_count(this.seq_count);
  }
};

FastaChecker.prototype.process_blob = function (blob, offset, chunk_size) {
  "use strict";
  var reader, me, alphabet;
  if (this.give_up) return;
  // set default parameter values
  if (typeof offset === "undefined") offset = 0;
  if (typeof chunk_size === "undefined") chunk_size = 1 << 10;
  // update the progress
  if (offset === 0) {
    if (typeof this.handler.begin == "function") this.handler.begin(blob.size);
  }
  if (typeof this.handler.progress == "function") {
    this.handler.progress(offset / blob.size, this.guess_alphabet());
  }
  // setup the reader
  me = this; // so we can access 'this' inside the closure
  reader = new FileReader();
  reader.onload = function(evt) {
    if (this.give_up) return;
    try {
      // validate the loaded chunk
      me.process_chunk(new Uint8Array(reader.result));
    } catch (e) {
      if (e == "BadEncodingException") {
        if (typeof me.handler.progress == "function") {
          me.handler.progress(1.0, me.guess_alphabet());
        }
        if (typeof me.handler.end == "function") me.handler.end();
        return;
      } else {
        throw e;
      }
    }
    if ((offset + chunk_size) >= blob.size) {
      me.process_end();
      alphabet = me.guess_alphabet();
      if (typeof me.handler.progress == "function") {
        me.handler.progress(1.0, alphabet);
      }
      if (typeof me.handler.end == "function") me.handler.end(alphabet);
    } else {
      // start loading the next chunk
      me.process_blob(blob, offset + chunk_size, chunk_size);
    }
  };
  // read the next chunk
  reader.readAsArrayBuffer(blob.slice(offset, offset + chunk_size));
};

FastaChecker.prototype.cancel = function () {
  "use strict";
  this.give_up = true;
  this.handler = {};
};

FastaChecker.prototype.guess_alphabet = function () {
  "use strict";
  var i, count_total, count_ACGTUN;
  // sum up all counts to get a total
  count_total = 0;
  for (i = 0; i < this.letter_counts.length; i++) {
    count_total += this.letter_counts[i];
  }
  if (count_total == 0) {
    return FastaChecker.ALPH_UNKNOWN;
  }
  //sum up counts for A, C, G, T, N and U
  count_ACGTUN = this.letter_counts[1] + this.letter_counts[3] + 
    this.letter_counts[7] + this.letter_counts[20] + this.letter_counts[14] + 
    this.letter_counts[21];
  // if the fraction of ACGTU and N is larger than 90 percent assume DNA, otherwise protein
  if ((count_ACGTUN / count_total) > 0.9) {
    return FastaChecker.ALPH_DNA;
  } else {
    return FastaChecker.ALPH_PROTEIN;
  }
};

