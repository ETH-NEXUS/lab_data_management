<script setup lang="ts">
import { computed, ref, watch } from 'vue'
import InventoryOrderOpenOrdersNotice from '~/components/inventory/orders/InventoryOrderOpenOrdersNotice.vue'
import { useInventoryMaterialsQuery } from '~/composables/inventory/useInventoryMaterialQuery'
import { useInventoryMaterialOrderUnitsQuery } from '~/composables/inventory/useInventoryMaterialUnitQuery'
import { useInventoryOrdersQuery } from '~/composables/inventory/useInventoryOrderQuery'
import { useInventoryOrderStore } from '~/stores/inventory/InventoryOrderStore'
import type { CreateInventoryOrderPayload, InventoryMaterialListItem, InventoryOrderListItem } from '~/types/inventory'
import { getErrorMessage } from '~/utils/errors'
import { findOpenOrdersForMaterial } from '~/utils/inventoryOpenOrders'

type Props = {
  open: boolean
  // Set when the window is opened for one stock item ("Order" button in the inventory).
  // The window then starts with this material and its first order unit, warns about open
  // orders of the material, and offers "Add to order list" / "Order now" instead of the status field.
  initialMaterialId?: number | null
}

type OrderFormState = {
  materialId: string
  orderUnitId: string
  amount: string
  orderDate: string
  status: string
  notes: string
}

const props = defineProps<Props>()

const emit = defineEmits<{
  (e: 'update:open', value: boolean): void
  (e: 'submit', payload: CreateInventoryOrderPayload): void
}>()

const { t } = useI18n()
const toast = useToast()
const inventoryOrderStore = useInventoryOrderStore()
const materialsQuery = useInventoryMaterialsQuery()
const ordersQuery = useInventoryOrdersQuery()
const isSubmitting = computed<boolean>(() => inventoryOrderStore.isCreatingOrder)

/**
 * Returns current local date as YYYY-MM-DD for `<input type="date">`.
 *
 * Returned data example:
 * - `'2026-04-08'`
 */
const getTodayDate = (): string => {
  const now = new Date()
  const year = String(now.getFullYear())
  const month = String(now.getMonth() + 1).padStart(2, '0')
  const day = String(now.getDate()).padStart(2, '0')
  return `${year}-${month}-${day}`
}

const isOpenedForMaterial = computed<boolean>(() => {
  return props.initialMaterialId != null && props.initialMaterialId > 0
})

const buildInitialFormState = (): OrderFormState => ({
  materialId: isOpenedForMaterial.value ? String(props.initialMaterialId) : '',
  orderUnitId: '',
  amount: '',
  orderDate: getTodayDate(),
  status: 'ordered',
  notes: '',
})

const formState = ref<OrderFormState>(buildInitialFormState())
const selectedMaterialIdRef = computed<number>(() => {
  const parsedId = Number.parseInt(formState.value.materialId, 10)
  return Number.isInteger(parsedId) && parsedId > 0 ? parsedId : 0
})
const materialOrderUnitsQuery = useInventoryMaterialOrderUnitsQuery(selectedMaterialIdRef)

const statusOptions = [
  { value: 'ordered', label: 'Ordered' },
  { value: 'tentative', label: 'Tentative' },
  { value: 'product_arrived', label: 'Product arrived' },
]

const orderUnitOptions = computed(() => {
  const materialUnits = materialOrderUnitsQuery.data.value ?? []
  return materialUnits.map((unit) => ({
    id: unit.id,
    label: unit.display_name || unit.unit?.label || unit.unit?.name || `Unit #${unit.id}`,
  }))
})

// Open orders ('ordered' or 'tentative') of the chosen material, shown as a warning.
const openOrdersForMaterial = computed<InventoryOrderListItem[]>(() => {
  if (!isOpenedForMaterial.value || selectedMaterialIdRef.value === 0) {
    return []
  }

  return findOpenOrdersForMaterial(ordersQuery.data.value ?? [], selectedMaterialIdRef.value)
})

const isOrderUnitsLoading = computed<boolean>(() => {
  return selectedMaterialIdRef.value > 0 && materialOrderUnitsQuery.isPending.value
})

// True when the chosen material has no unit marked as an order unit, so it cannot be ordered yet.
const hasNoOrderUnits = computed<boolean>(() => {
  return (
    selectedMaterialIdRef.value > 0 && materialOrderUnitsQuery.isSuccess.value && orderUnitOptions.value.length === 0
  )
})

// The status the form was last sent with, so the loading spinner is shown on the button that was clicked.
const submittedStatus = ref('')

const orderUnitsErrorMessage = computed<string | null>(() => {
  const err = materialOrderUnitsQuery.error.value
  if (!err) {
    return null
  }
  return getErrorMessage(err)
})

const sortedMaterials = computed<InventoryMaterialListItem[]>(() => {
  const materials = [...(materialsQuery.data.value ?? [])]
  materials.sort((leftMaterial, rightMaterial) => {
    const leftLabel = (leftMaterial.label || leftMaterial.product_name || '').toLowerCase()
    const rightLabel = (rightMaterial.label || rightMaterial.product_name || '').toLowerCase()
    return leftLabel.localeCompare(rightLabel)
  })
  return materials
})

/**
 * Determines whether all required fields are valid for submission.
 *
 * Checked values:
 * - materialId: positive integer
 * - orderUnitId: positive integer
 * - amount: finite number > 0
 * - orderDate: non-empty YYYY-MM-DD
 * - status: non-empty
 */
const canSubmit = computed<boolean>(() => {
  if (isSubmitting.value || isOrderUnitsLoading.value) {
    return false
  }

  // Saving waits for the check of open orders, so an order is not saved before the warning could appear.
  if (isOpenedForMaterial.value && ordersQuery.isFetching.value) {
    return false
  }

  const materialId = Number.parseInt(formState.value.materialId, 10)
  const orderUnitId = Number.parseInt(formState.value.orderUnitId, 10)
  const amountValue = Number(formState.value.amount)
  const orderDate = formState.value.orderDate.trim()
  const status = formState.value.status.trim()

  return (
    Number.isInteger(materialId) &&
    materialId > 0 &&
    Number.isInteger(orderUnitId) &&
    orderUnitId > 0 &&
    Number.isFinite(amountValue) &&
    amountValue > 0 &&
    orderDate !== '' &&
    status !== ''
  )
})

watch(
  () => props.open,
  (isOpen) => {
    if (!isOpen) {
      return
    }

    formState.value = buildInitialFormState()

    // The open-orders warning must not rely on a list loaded long ago:
    // a colleague may have ordered the material in the meantime.
    if (isOpenedForMaterial.value) {
      void ordersQuery.refetch()
    }
  },
  // The inventory page creates this window already open, so the first value counts too.
  { immediate: true },
)

watch(
  () => formState.value.materialId,
  (materialIdText) => {
    formState.value.orderUnitId = ''
    if (materialIdText.trim() === '') {
      return
    }
  },
)

// When opened for a material, the first order unit is chosen for the user (most materials have one).
// It runs again whenever the unit list changes, so a unit that does not belong to the
// chosen material is never kept.
watch(
  [() => props.open, orderUnitOptions],
  () => {
    if (!props.open || !isOpenedForMaterial.value) {
      return
    }

    const availableUnitIds = orderUnitOptions.value.map((unitOption) => String(unitOption.id))
    if (!availableUnitIds.includes(formState.value.orderUnitId)) {
      formState.value.orderUnitId = availableUnitIds[0] ?? ''
    }
  },
  { immediate: true },
)

const closeModal = (): void => {
  emit('update:open', false)
}

/**
 * Converts YYYY-MM-DD date input into ISO datetime accepted by order API.
 *
 * Input example:
 * - `'2026-04-08'`
 *
 * Returned value example:
 * - `'2026-04-08T00:00:00Z'`
 */
const toApiDateTime = (dateValue: string): string => `${dateValue}T00:00:00Z`

/**
 * Checks the form and sends the order to the parent component.
 *
 * Input examples:
 * - `'ordered'` ("Order now"), `'tentative'` ("Add to order list")
 * - `formState.status` when the status is picked in the status field
 */
const submitForm = (statusToSave: string): void => {
  const materialId = Number.parseInt(formState.value.materialId, 10)
  const orderUnitId = Number.parseInt(formState.value.orderUnitId, 10)
  const amountValue = Number(formState.value.amount)
  const orderDate = formState.value.orderDate.trim()
  const status = statusToSave.trim()

  if (!Number.isInteger(materialId) || materialId <= 0) {
    toast.add({
      title: 'Material is required',
      color: 'warning',
      duration: 2500,
    })
    return
  }

  if (!Number.isInteger(orderUnitId) || orderUnitId <= 0) {
    toast.add({
      title: 'Order unit is required',
      color: 'warning',
      duration: 2500,
    })
    return
  }

  if (!Number.isFinite(amountValue) || amountValue <= 0) {
    toast.add({
      title: 'Amount must be greater than zero',
      color: 'warning',
      duration: 2500,
    })
    return
  }

  if (orderDate === '') {
    toast.add({
      title: 'Order date is required',
      color: 'warning',
      duration: 2500,
    })
    return
  }

  if (status === '') {
    toast.add({
      title: 'Status is required',
      color: 'warning',
      duration: 2500,
    })
    return
  }

  submittedStatus.value = status
  emit('submit', {
    material_id: materialId,
    order_unit_id: orderUnitId,
    amount: String(amountValue),
    order_date: toApiDateTime(orderDate),
    status,
    notes: formState.value.notes.trim() || null,
  })
}
</script>

<template>
  <UModal
    :open="props.open"
    title="Add order"
    description="Create a new inventory order entry."
    class="w-full sm:max-w-2xl"
    :ui="{ content: 'rounded-2xl bg-white shadow-md' }"
    @update:open="(isOpen) => emit('update:open', isOpen)"
  >
    <template #body>
      <div class="space-y-4 p-6">
        <InventoryOrderOpenOrdersNotice
          v-if="isOpenedForMaterial"
          :open-orders="openOrdersForMaterial"
          :is-loading="ordersQuery.isFetching.value"
          :has-error="ordersQuery.isError.value"
        />

        <div class="grid gap-4 sm:grid-cols-2">
          <div class="space-y-1">
            <label class="block text-sm font-medium text-slate-700">Material</label>
            <select
              v-model="formState.materialId"
              class="w-full rounded-md border border-slate-200 bg-white px-3 py-2 text-sm text-slate-700 outline-none focus:border-blue-300 focus:ring-2 focus:ring-blue-300/50"
              :disabled="materialsQuery.isPending.value || isSubmitting"
            >
              <option value="">
                {{ materialsQuery.isPending.value ? 'Loading materials...' : 'Select material' }}
              </option>
              <option v-for="material in sortedMaterials" :key="material.id" :value="String(material.id)">
                {{ material.label || material.product_name || `Material #${material.id}` }}
              </option>
            </select>
          </div>

          <div class="space-y-1">
            <label class="block text-sm font-medium text-slate-700">Order unit</label>
            <select
              v-model="formState.orderUnitId"
              class="w-full rounded-md border border-slate-200 bg-white px-3 py-2 text-sm text-slate-700 outline-none focus:border-blue-300 focus:ring-2 focus:ring-blue-300/50 disabled:cursor-not-allowed disabled:opacity-70"
              :disabled="isOrderUnitsLoading || formState.materialId === '' || isSubmitting"
            >
              <option value="">
                {{
                  isOrderUnitsLoading
                    ? 'Loading units...'
                    : orderUnitsErrorMessage
                      ? 'Failed to load units'
                      : orderUnitOptions.length > 0
                        ? 'Select order unit'
                        : 'No order units available'
                }}
              </option>
              <option v-for="unitOption in orderUnitOptions" :key="unitOption.id" :value="String(unitOption.id)">
                {{ unitOption.label }}
              </option>
            </select>
            <p v-if="orderUnitsErrorMessage" class="text-xs text-red-600">
              {{ orderUnitsErrorMessage }}
            </p>
            <p v-else-if="isOpenedForMaterial && hasNoOrderUnits" class="text-xs text-amber-700">
              {{ t('inventory.orders.create_modal.no_order_units') }}
            </p>
          </div>

          <div class="space-y-1">
            <label class="block text-sm font-medium text-slate-700">Amount</label>
            <input
              v-model="formState.amount"
              type="number"
              min="0.000001"
              step="0.000001"
              class="w-full rounded-md border border-slate-200 bg-white px-3 py-2 text-sm text-slate-700 outline-none focus:border-blue-300 focus:ring-2 focus:ring-blue-300/50"
              :disabled="isSubmitting"
            />
          </div>

          <div class="space-y-1">
            <label class="block text-sm font-medium text-slate-700">Order date</label>
            <input
              v-model="formState.orderDate"
              type="date"
              class="w-full rounded-md border border-slate-200 bg-white px-3 py-2 text-sm text-slate-700 outline-none focus:border-blue-300 focus:ring-2 focus:ring-blue-300/50"
              :disabled="isSubmitting"
            />
          </div>

          <div v-if="!isOpenedForMaterial" class="space-y-1 sm:col-span-2">
            <label class="block text-sm font-medium text-slate-700">Status</label>
            <select
              v-model="formState.status"
              class="w-full rounded-md border border-slate-200 bg-white px-3 py-2 text-sm text-slate-700 outline-none focus:border-blue-300 focus:ring-2 focus:ring-blue-300/50"
              :disabled="isSubmitting"
            >
              <option v-for="statusOption in statusOptions" :key="statusOption.value" :value="statusOption.value">
                {{ statusOption.label }}
              </option>
            </select>
          </div>

          <div class="space-y-1 sm:col-span-2">
            <label class="block text-sm font-medium text-slate-700">Notes</label>
            <textarea
              v-model="formState.notes"
              rows="3"
              class="w-full rounded-md border border-slate-200 bg-white px-3 py-2 text-sm text-slate-700 outline-none focus:border-blue-300 focus:ring-2 focus:ring-blue-300/50"
              :disabled="isSubmitting"
            />
          </div>
        </div>
      </div>
    </template>

    <template #footer>
      <div class="flex w-full justify-end gap-2 px-6 pb-6">
        <UButton variant="ghost" color="neutral" label="Cancel" :disabled="isSubmitting" @click="closeModal" />
        <template v-if="isOpenedForMaterial">
          <UButton
            color="primary"
            variant="soft"
            :label="t('inventory.orders.create_modal.add_to_order_list')"
            :loading="isSubmitting && submittedStatus === 'tentative'"
            :disabled="!canSubmit"
            @click="submitForm('tentative')"
          />
          <UButton
            color="primary"
            :label="t('inventory.orders.create_modal.order_now')"
            :loading="isSubmitting && submittedStatus === 'ordered'"
            :disabled="!canSubmit"
            @click="submitForm('ordered')"
          />
        </template>
        <UButton
          v-else
          color="primary"
          label="Add order"
          :loading="isSubmitting"
          :disabled="!canSubmit"
          @click="submitForm(formState.status)"
        />
      </div>
    </template>
  </UModal>
</template>
