"""Read-only CUDA driver/device probe; no context, allocations, or kernels."""
import ctypes as ct
import json
from pathlib import Path

cuda = ct.CDLL('/usr/lib/wsl/lib/libcuda.so.1')
cuda.cuInit.argtypes = [ct.c_uint]
cuda.cuDeviceGet.argtypes = [ct.POINTER(ct.c_int),ct.c_int]
cuda.cuDeviceGetCount.argtypes = [ct.POINTER(ct.c_int)]
cuda.cuDriverGetVersion.argtypes = [ct.POINTER(ct.c_int)]
cuda.cuDeviceGetName.argtypes = [ct.c_char_p,ct.c_int,ct.c_int]
cuda.cuDeviceGetAttribute.argtypes = [ct.POINTER(ct.c_int),ct.c_int,ct.c_int]
cuda.cuDeviceTotalMem_v2.argtypes = [ct.POINTER(ct.c_size_t),ct.c_int]
cuda.cuGetErrorString.argtypes = [ct.c_int,ct.POINTER(ct.c_char_p)]

def checked(name,*args):
    status = getattr(cuda,name)(*args)
    if status:
        message = ct.c_char_p()
        cuda.cuGetErrorString(status,ct.byref(message))
        raise RuntimeError(f'{name}: {status}: {message.value!r}')

checked('cuInit',0)
count, version = ct.c_int(), ct.c_int()
checked('cuDeviceGetCount',ct.byref(count))
checked('cuDriverGetVersion',ct.byref(version))
result = {'driver_initialization':'success','device_count':count.value,
          'driver_api_version':version.value,'devices':[],
          'probe_scope':'driver/device queries only; no context, allocation, or benchmark'}
attributes = {16:'multiprocessor_count',75:'compute_capability_major',
              76:'compute_capability_minor',87:'single_to_double_precision_perf_ratio'}
for ordinal in range(count.value):
    device, memory = ct.c_int(), ct.c_size_t()
    name = ct.create_string_buffer(256)
    checked('cuDeviceGet',ct.byref(device),ordinal)
    checked('cuDeviceGetName',name,len(name),device.value)
    checked('cuDeviceTotalMem_v2',ct.byref(memory),device.value)
    record = {'ordinal':ordinal,'name':name.value.decode(),'memory_bytes':memory.value}
    for attribute,label in attributes.items():
        value = ct.c_int()
        checked('cuDeviceGetAttribute',ct.byref(value),attribute,device.value)
        record[label] = value.value
    result['devices'].append(record)
destination = Path(__file__).with_name('cuda_driver_probe.json')
destination.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
print(json.dumps(result,indent=2))
