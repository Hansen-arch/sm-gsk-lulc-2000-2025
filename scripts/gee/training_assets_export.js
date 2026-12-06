// ============================================================
// ONE-TIME: EXPORT CODE EDITOR GEOMETRY IMPORTS -> GEE ASSETS
// ------------------------------------------------------------
// WHY: training polygons (hutan_2000, air_2025, ...) are geometry
// imports in the Code Editor session. The Python API cannot read
// them. This snippet converts each import into a permanent GEE
// table asset: projects/loyal-aileron-473318-c6/assets/train_<class>_<epoch>
//
// HOW TO RUN (one-time, ~2 minutes):
//   1. Open the classification script in the Code Editor (so the
//      geometry imports hutan_2000 ... air_2025 are loaded).
//   2. Paste this snippet at the BOTTOM of the script and Run.
//   3. Open the Tasks tab -> run all generated tasks (no config
//      needed, they target the project asset root directly).
//   4. When all tasks finish, verify from terminal:
//        python 05_Processing/lulc_pipeline.py check
//
// NOTE: safe to re-run. Export overwrites the same asset names.
// ============================================================

var PROJECT_ROOT = 'projects/loyal-aileron-473318-c6/assets';

var CLASSES = [
  {key: 'hutan',       v: 1, name: 'Hutan'},
  {key: 'belukar',     v: 2, name: 'Belukar'},
  {key: 'perkebunan',  v: 3, name: 'Perkebunan'},
  {key: 'terbuka',     v: 4, name: 'Terbuka'},
  {key: 'air',         v: 5, name: 'Air'}
];
var EPOCHS = ['2000', '2016', '2025'];

var nTasks = 0, nMissing = 0;

EPOCHS.forEach(function(ep) {
  CLASSES.forEach(function(c) {
    // geometry imports are bare variables: hutan_2000 etc.
    var varName = c.key + '_' + ep;
    var fc;
    try {
      fc = eval(varName);   // geometry import exists in this session
    } catch (e) {
      fc = undefined;
    }
    if (typeof fc === 'undefined' || fc === null) {
      print('[SKIP] ' + varName + ' (no import in this session)');
      nMissing++;
      return;
    }
    var tagged = fc.map(function(f) {
      return f.set({lulc: c.v, epoch: ep, source: c.name});
    });
    var desc = 'train_' + c.key + '_' + ep;
    Export.table.toAsset({
      collection: tagged,
      description: desc,
      assetId: PROJECT_ROOT + '/' + desc
    });
    nTasks++;
    print('[TASK] ' + desc + '  (' + varName + ' -> lulc=' + c.v + ')');
  });
});

print('---------------------------------------------');
print('Export tasks created: ' + nTasks +
      ' | missing imports: ' + nMissing);
print('Open the Tasks tab and RUN each task.');
print('After completion, the Python pipeline finds them as');
print('  ' + PROJECT_ROOT + '/train_<class>_<epoch>');
print('Then run:  python 05_Processing/lulc_pipeline.py check');
