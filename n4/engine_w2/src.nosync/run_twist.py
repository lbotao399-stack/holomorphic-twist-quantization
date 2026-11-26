import sys, json, time
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import hk2 as H
H.activate('new')
import hk2_twist as TW
t0 = time.time()
done = TW.run(log=lambda s: print(s, flush=True))
rows, ok, comp = TW.compare(done)
json.dump({'rows': rows, 'all_equal_to_former': ok, 'former_comparison_table': comp, 'seconds': round(time.time() - t0, 1)},
          open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.dirname(__import__('os').path.abspath(__file__))), 'out.nosync', 'twist', 'compare_new_vs_former.json'), 'w'), indent=1, default=str)
print('ALL EQUAL:', ok, 'time %.1f' % (time.time() - t0))
