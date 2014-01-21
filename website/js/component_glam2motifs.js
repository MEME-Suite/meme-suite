
var Glam2Input = function(container) {
  "use strict";
  var me;
  me = this;
  // parameters
  this.container = container;
  // get the source selector
  this.source = this.container.querySelector("select.motif_source");
  // activate motif editor
  this._source_update();
  // add event listeners
  // detect changes in the motif source selection
  this.source.addEventListener("change", function() { me._source_update(); }, false);
};

Glam2Input.prototype._source_update = function() {
  "use strict";
  var classes;
  classes = this.container.className;
  this.container.className = classes.replace(/(file|embed)/, this.source.value);
};
