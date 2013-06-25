

var SequenceInput = function(container, editor_area, editor_backdrop) {
  "use strict";
  this.container = container;
  this.editor_area = editor_area;
  this.editor_backdrop = editor_backdrop;
};

SequenceInput.prototype.set_source = function(source) {
  "use strict";
  var classes, i, seen;
  if (!/^(text|file|embed)$/.test(source)) source = "db";
  classes = this.container.className.replace(/^\s+/, '').replace(/\s+$/, '').split(/\s+/);
  seen = false;
  for (i = 0; i < classes.length; i++) {
    if (!seen && classes[i] == source) {
      seen = true;
    } else  if (/^(text|file|embed|db)$/.test(classes[i])) {
      classes.splice(i, 1);
      i--;
    }
  }
  if (!seen) classes.push(source);
  this.container.className = classes.join(" ");
};

SequenceInput.prototype.update = function() {
  "use strict";
  var nodes;
  nodes = document.createTextNode(this.editor_area.value);
  if (this.editor_backdrop.firstChild) {
    this.editor_backdrop.replaceChild(nodes, this.editor_backdrop.firstChild);
  } else {
    this.editor_backdrop.appendChild(nodes);
  }
};

SequenceInput.activate = function(container) {
  var source, editor, editor_area, editor_backdrop;
  var controler;
  // make sure this hasn't been activated yet
  if (/\bactive\b/.test(container.className)) return;
  // lookup relevent components
  source = container.querySelector(".sequence_source");
  editor = container.querySelector(".editor");
  editor_area = editor.querySelector("textarea");
  editor_backdrop = editor.querySelector("span");
  // setup
  controler = new SequenceInput(container, editor_area, editor_backdrop);
  controler.set_source(source.value);
  controler.update();
  // add listeners
  source.addEventListener('change', function() {
    controler.set_source(source.value);
  }, false);
  // detect typing or pasting into motif text area
  editor_area.addEventListener('input', function() {
    controler.update(); 
  }, false);

};

SequenceInput.activate_all = function() {
  var targets = document.querySelectorAll('.sequence_input');
  var i = targets.length;
  while (i--) {
    SequenceInput.activate(targets[i]);
  }
};
